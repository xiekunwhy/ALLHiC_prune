#include "Prune.h"
#include <climits>
#include <htslib/sam.h>
#include <htslib/bgzf.h>
#include <htslib/thread_pool.h>

namespace {

static inline bool is_little_endian() {
	const uint16_t x = 1;
	return (*(const uint8_t *)&x) == 1;
}

class PairCountMap {
private:
	static constexpr uint64_t EMPTY_KEY = ~0ULL;
	struct Slot {
		uint64_t key;
		int64_t val;
	};
	std::vector<Slot> slots;
	size_t mask;
	size_t count;

	static inline uint64_t hash_u64(uint64_t x) {
		x ^= x >> 30;
		x *= 0xbf58476d1ce4e5b9ULL;
		x ^= x >> 27;
		x *= 0x94d049bb133111ebULL;
		x ^= x >> 31;
		return x;
	}

	void rehash(size_t new_cap) {
		std::vector<Slot> ns(new_cap, {EMPTY_KEY, 0});
		size_t nmask = new_cap - 1;
		for (size_t i = 0; i < slots.size(); i++) {
			uint64_t k = slots[i].key;
			if (k != EMPTY_KEY) {
				size_t idx = (size_t)hash_u64(k) & nmask;
				while (ns[idx].key != EMPTY_KEY) {
					idx = (idx + 1) & nmask;
				}
				ns[idx].key = k;
				ns[idx].val = slots[i].val;
			}
		}
		slots.swap(ns);
		mask = nmask;
	}

public:
	explicit PairCountMap(size_t init_cap = 65536) : mask(0), count(0) {
		size_t cap = 1024;
		while (cap < init_cap) {
			cap <<= 1;
		}
		slots.assign(cap, {EMPTY_KEY, 0});
		mask = cap - 1;
	}

	inline void add(uint64_t key, int64_t delta) {
		if ((count + 1) * 10 >= slots.size() * 6) {
			rehash(slots.size() << 1);
		}
		size_t idx = (size_t)hash_u64(key) & mask;
		while (true) {
			uint64_t k = slots[idx].key;
			if (k == key) {
				slots[idx].val += delta;
				return;
			}
			if (k == EMPTY_KEY) {
				slots[idx].key = key;
				slots[idx].val = delta;
				count++;
				return;
			}
			idx = (idx + 1) & mask;
		}
	}

	size_t size() const { return count; }

	template <typename Fn>
	void for_each(Fn fn) const {
		for (size_t i = 0; i < slots.size(); i++) {
			if (slots[i].key != EMPTY_KEY) {
				fn(slots[i].key, slots[i].val);
			}
		}
	}
};

// Buffered BGZF reader for zero-parse BAM record scanning on little-endian hosts
class BgzfStreamBuf {
private:
	BGZF *fp;
	std::vector<uint8_t> buf;
	size_t pos;
	size_t avail;
	bool err;

public:
	BgzfStreamBuf(BGZF *bgzf, size_t cap = (4u << 20)) : fp(bgzf), buf(cap), pos(0), avail(0), err(false) {}

	inline bool has_error() const { return err; }
	inline size_t capacity() const { return buf.size(); }
	inline size_t remaining() const { return avail - pos; }
	inline const uint8_t *ptr() const { return buf.data() + pos; }
	inline void advance(size_t n) { pos += n; }

	// Returns: 1 if >= need bytes available, 0 if clean EOF with 0 bytes left, -1 on truncation/IO error
	inline int ensure(size_t need, bool allow_clean_eof = false) {
		if (avail - pos >= need) {
			return 1;
		}
		size_t rem = avail - pos;
		if (rem > 0 && pos > 0) {
			std::memmove(buf.data(), buf.data() + pos, rem);
		}
		pos = 0;
		avail = rem;
		while (avail < need) {
			ssize_t r = bgzf_read(fp, buf.data() + avail, buf.size() - avail);
			if (r < 0) {
				err = true;
				return -1;
			}
			if (r == 0) {
				if (allow_clean_eof && avail == 0) {
					return 0;
				}
				err = true;
				return -1;
			}
			avail += (size_t)r;
		}
		return 1;
	}

	inline bool skip_bytes(size_t n) {
		size_t rem = avail - pos;
		if (rem >= n) {
			pos += n;
			return true;
		}
		n -= rem;
		pos = 0;
		avail = 0;
		while (n > 0) {
			size_t chunk = (n > buf.size()) ? buf.size() : n;
			ssize_t r = bgzf_read(fp, buf.data(), chunk);
			if (r <= 0) {
				err = true;
				return false;
			}
			n -= (size_t)r;
		}
		return true;
	}

	inline bool copy_bytes_to(BGZF *out_fp, size_t n) {
		size_t rem = avail - pos;
		if (rem > 0) {
			size_t take = (rem < n) ? rem : n;
			if (bgzf_write(out_fp, buf.data() + pos, take) != (ssize_t)take) {
				err = true;
				return false;
			}
			pos += take;
			n -= take;
		}
		if (n == 0) {
			return true;
		}
		pos = 0;
		avail = 0;
		while (n > 0) {
			size_t chunk = (n > buf.size()) ? buf.size() : n;
			ssize_t r = bgzf_read(fp, buf.data(), chunk);
			if (r <= 0) {
				err = true;
				return false;
			}
			if (bgzf_write(out_fp, buf.data(), (size_t)r) != r) {
				err = true;
				return false;
			}
			n -= (size_t)r;
		}
		return true;
	}
};

static inline bool flush_outbuf(BGZF *out_fp, std::vector<uint8_t> &outbuf, size_t &outpos) {
	if (outpos == 0) {
		return true;
	}
	ssize_t w = bgzf_write(out_fp, outbuf.data(), outpos);
	if (w != (ssize_t)outpos) {
		return false;
	}
	outpos = 0;
	return true;
}

} // namespace


Prune::Prune() {
	this->bamfile = "";
	this->table = "";
	this->outbam = "pruning.bam";
	this->threads = 4;
	this->comp_level = -1;
	this->n_targets = 0;
}

Prune::Prune(std::string bamfile, std::string table, std::string outbam, int threads, int comp_level) {
	this->bamfile = bamfile;
	this->table = table;
	this->outbam = outbam.empty() ? "pruning.bam" : outbam;
	this->threads = (threads > 0) ? threads : 1;
	this->comp_level = comp_level;
	this->n_targets = 0;
}

Prune::~Prune() {}


void Prune::SetParameter(std::string bamfile, std::string table, std::string outbam, int threads, int comp_level) {
	this->bamfile = bamfile;
	this->table = table;
	this->outbam = outbam.empty() ? "pruning.bam" : outbam;
	this->threads = (threads > 0) ? threads : 1;
	this->comp_level = comp_level;
}


// Read BAM file (multithreaded BGZF + buffered raw scan) and build CSR adjacency graph + contig index
bool Prune::GeneratePairsAndCtgs() {
	if (bamfile.empty() || table.empty()) {
		return false;
	}

	htsFile *inbam = hts_open(bamfile.c_str(), "rb");
	if (!inbam) {
		std::cerr << "ERROR: cannot open input bam: " << bamfile << std::endl;
		return false;
	}

	htsThreadPool tpool = {NULL, 0};
	if (threads > 1) {
		tpool.pool = hts_tpool_init(threads);
		if (tpool.pool) {
			hts_set_opt(inbam, HTS_OPT_THREAD_POOL, &tpool);
		}
	}

	sam_hdr_t *hdr = sam_hdr_read(inbam);
	if (!hdr) {
		std::cerr << "ERROR: cannot read header from bam: " << bamfile << std::endl;
		hts_close(inbam);
		if (tpool.pool) hts_tpool_destroy(tpool.pool);
		return false;
	}

	n_targets = hdr->n_targets;
	std::vector<uint8_t> seen_ctg((size_t)n_targets, 0);
	PairCountMap pair_counts(65536);

	const uint64_t NO_KEY = ~0ULL;
	uint64_t last_key = NO_KEY;
	int64_t last_run = 0;
	bool io_ok = true;

	const htsFormat *infmt = hts_get_format(inbam);
	if (is_little_endian() && infmt && infmt->format == bam && inbam->fp.bgzf != NULL) {
		// Fast path: stream raw BGZF blocks in 4 MB chunks, reading only block_size + tid + mtid
		BgzfStreamBuf reader(inbam->fp.bgzf, 4u << 20);
		while (true) {
			int st = reader.ensure(4, true);
			if (st == 0) {
				break;
			}
			if (st < 0) {
				io_ok = false;
				break;
			}
			uint32_t bsz = 0;
			std::memcpy(&bsz, reader.ptr(), 4);
			reader.advance(4);
			if (bsz < 32) {
				io_ok = false;
				break;
			}
			if (reader.ensure(32, false) <= 0) {
				io_ok = false;
				break;
			}
			int32_t ctg1 = -1, ctg2 = -1;
			std::memcpy(&ctg1, reader.ptr(), 4);
			std::memcpy(&ctg2, reader.ptr() + 20, 4);
			reader.advance(32);
			if (!reader.skip_bytes((size_t)(bsz - 32))) {
				io_ok = false;
				break;
			}
			if ((unsigned)ctg1 >= (unsigned)n_targets || (unsigned)ctg2 >= (unsigned)n_targets) {
				continue;
			}
			seen_ctg[(size_t)ctg1] = 1;
			if (ctg1 == ctg2) {
				continue;
			}
			seen_ctg[(size_t)ctg2] = 1;
			const uint64_t key = pack_pair(ctg1, ctg2);
			if (key == last_key) {
				last_run++;
			} else {
				if (last_key != NO_KEY) {
					pair_counts.add(last_key, last_run);
				}
				last_key = key;
				last_run = 1;
			}
		}
	} else {
		// Generic fallback for non-BAM or big-endian platforms
		bam1_t *rec = bam_init1();
		int res;
		while ((res = sam_read1(inbam, hdr, rec)) >= 0) {
			const int ctg1 = rec->core.tid;
			const int ctg2 = rec->core.mtid;
			if ((unsigned)ctg1 >= (unsigned)n_targets || (unsigned)ctg2 >= (unsigned)n_targets) {
				continue;
			}
			seen_ctg[(size_t)ctg1] = 1;
			if (ctg1 == ctg2) {
				continue;
			}
			seen_ctg[(size_t)ctg2] = 1;
			const uint64_t key = pack_pair(ctg1, ctg2);
			if (key == last_key) {
				last_run++;
			} else {
				if (last_key != NO_KEY) {
					pair_counts.add(last_key, last_run);
				}
				last_key = key;
				last_run = 1;
			}
		}
		bam_destroy1(rec);
		if (res < -1) {
			io_ok = false;
		}
	}

	if (last_key != NO_KEY) {
		pair_counts.add(last_key, last_run);
	}

	// Build ctgidxdb once from observed BAM contigs (100% identical semantics to per-read insert)
	ctgidxdb.clear();
	size_t seen_num = 0;
	for (int i = 0; i < n_targets; i++) {
		if (seen_ctg[(size_t)i]) seen_num++;
	}
	ctgidxdb.reserve(seen_num + 16);
	for (int i = 0; i < n_targets; i++) {
		if (seen_ctg[(size_t)i]) {
			ctgidxdb.emplace(hdr->target_name[i], i);
		}
	}

	int close_rc = hts_close(inbam);
	sam_hdr_destroy(hdr);
	if (tpool.pool) {
		hts_tpool_destroy(tpool.pool);
	}
	if (!io_ok || close_rc < 0) {
		std::cerr << "ERROR: truncated or corrupted bam: " << bamfile << std::endl;
		return false;
	}

	// Materialize bidirectional CSR adjacency list for O(deg) neighbor traversal in Stage 2
	std::vector<size_t> deg((size_t)n_targets, 0);
	pair_counts.for_each([&](uint64_t key, int64_t) {
		uint32_t u = (uint32_t)(key >> 32);
		uint32_t v = (uint32_t)(key & 0xFFFFFFFFU);
		deg[u]++;
		deg[v]++;
	});

	adj_off.assign((size_t)n_targets + 1, 0);
	for (int i = 0; i < n_targets; i++) {
		adj_off[(size_t)i + 1] = adj_off[(size_t)i] + deg[(size_t)i];
	}

	adj_edges.resize(adj_off[(size_t)n_targets]);
	std::vector<size_t> cursor = adj_off;
	pair_counts.for_each([&](uint64_t key, int64_t cnt) {
		int32_t u = (int32_t)(key >> 32);
		int32_t v = (int32_t)(key & 0xFFFFFFFFU);
		adj_edges[cursor[(size_t)u]++] = {v, cnt};
		adj_edges[cursor[(size_t)v]++] = {u, cnt};
	});

	return true;
}

// Generate allelic and non-best cross-allelic pairs to prune (O(R * P * d_avg) with flat arrays)
bool Prune::GenerateRemovedb() {
	std::ifstream fin;
	std::vector<char> io_buf(1 << 20);
	fin.rdbuf()->pubsetbuf(io_buf.data(), (std::streamsize)io_buf.size());
	fin.open(table);
	if (!fin) {
		std::cerr << "ERROR: cannot open allele table: " << table << std::endl;
		return false;
	}

	removed_pairs.clear();
	has_removed.assign((size_t)n_targets, 0);

	std::vector<int> row_mark((size_t)n_targets, 0);
	std::vector<int> seen_stamp((size_t)n_targets, 0);
	std::vector<int> retain_ctg((size_t)n_targets, -1);
	std::vector<int64_t> retain_num((size_t)n_targets, 0);

	std::vector<std::pair<size_t, size_t>> tokens;
	tokens.reserve(32);
	std::vector<int> valid_ctgs;
	valid_ctgs.reserve(32);
	std::string temp;
	std::string tok;

	int cur_row_id = 0;
	long long skipped_missing = 0;

	while (std::getline(fin, temp)) {
		if (!temp.empty() && temp.back() == '\r') {
			temp.pop_back();
		}
		if (temp.empty() || temp[0] == '#') {
			continue;
		}

		// Zero-allocation tab split matching strtok(buf, "\t") behavior
		tokens.clear();
		size_t pos = 0;
		const size_t len = temp.size();
		while (pos < len) {
			while (pos < len && temp[pos] == '\t') pos++;
			if (pos >= len) break;
			size_t start = pos;
			while (pos < len && temp[pos] != '\t') pos++;
			tokens.emplace_back(start, pos - start);
		}
		if (tokens.size() <= 3) {
			continue;
		}

		if (cur_row_id == INT_MAX) {
			std::fill(row_mark.begin(), row_mark.end(), 0);
			std::fill(seen_stamp.begin(), seen_stamp.end(), 0);
			cur_row_id = 0;
		}
		cur_row_id++;

		// Only keep contigs that actually exist in ctgidxdb, preserving first-seen row order
		valid_ctgs.clear();
		for (size_t i = 2; i < tokens.size(); i++) {
			tok.assign(temp, tokens[i].first, tokens[i].second);
			auto it = ctgidxdb.find(tok);
			if (it == ctgidxdb.end()) {
				skipped_missing++;
				continue;
			}
			int tid = it->second;
			if (row_mark[(size_t)tid] != cur_row_id) {
				row_mark[(size_t)tid] = cur_row_id;
				valid_ctgs.push_back(tid);
			}
		}
		if (valid_ctgs.size() < 2) {
			continue;
		}

		// Step A: prune all intra-row allelic pairs
		for (size_t i = 0; i + 1 < valid_ctgs.size(); i++) {
			const int ctg1 = valid_ctgs[i];
			for (size_t j = i + 1; j < valid_ctgs.size(); j++) {
				const int ctg2 = valid_ctgs[j];
				removed_pairs.insert(pack_pair(ctg1, ctg2));
				has_removed[(size_t)ctg1] = 1;
				has_removed[(size_t)ctg2] = 1;
			}
		}

		// Step B: for each external neighbor ctg2, retain only the strongest link to this row
		// Iterating valid_ctgs in exact row order preserves original tie-breaking semantics.
		for (size_t i = 0; i < valid_ctgs.size(); i++) {
			const int ctg1 = valid_ctgs[i];
			const size_t beg = adj_off[(size_t)ctg1];
			const size_t end = adj_off[(size_t)ctg1 + 1];
			for (size_t e = beg; e < end; e++) {
				const int ctg2 = adj_edges[e].nbr;
				if (row_mark[(size_t)ctg2] == cur_row_id) {
					continue;
				}
				const int64_t num_r = adj_edges[e].cnt;
				if (seen_stamp[(size_t)ctg2] != cur_row_id) {
					seen_stamp[(size_t)ctg2] = cur_row_id;
					retain_ctg[(size_t)ctg2] = ctg1;
					retain_num[(size_t)ctg2] = num_r;
				} else if (num_r > retain_num[(size_t)ctg2]) {
					const int prectg1 = retain_ctg[(size_t)ctg2];
					removed_pairs.insert(pack_pair(prectg1, ctg2));
					has_removed[(size_t)prectg1] = 1;
					has_removed[(size_t)ctg2] = 1;
					retain_ctg[(size_t)ctg2] = ctg1;
					retain_num[(size_t)ctg2] = num_r;
				} else {
					removed_pairs.insert(pack_pair(ctg1, ctg2));
					has_removed[(size_t)ctg1] = 1;
					has_removed[(size_t)ctg2] = 1;
				}
			}
		}
	}

	// Free Stage 1/2 graphs before Stage 3 BAM writing
	ctgidxdb.clear();
	std::vector<size_t>().swap(adj_off);
	std::vector<AdjEdge>().swap(adj_edges);

	if (skipped_missing > 0) {
		std::cerr << "Notice: skipped " << skipped_missing << " contig entries in allele table absent from Hi-C BAM." << std::endl;
	}
	return true;
}

// Create pruned BAM file (shared multithreaded BGZF + 4MB raw BAM record pass-through)
long long Prune::CreatePrunedBam() {
	htsFile *in = hts_open(bamfile.c_str(), "rb");
	if (!in) {
		std::cerr << "ERROR: cannot open input bam: " << bamfile << std::endl;
		return -1;
	}

	std::string out_mode = "wb";
	if (comp_level >= 0 && comp_level <= 9) {
		out_mode.push_back((char)('0' + comp_level));
	}
	htsFile *out = hts_open(outbam.c_str(), out_mode.c_str());
	if (!out) {
		std::cerr << "ERROR: cannot open output bam: " << outbam << std::endl;
		hts_close(in);
		return -1;
	}

	htsThreadPool tpool = {NULL, 0};
	if (threads > 1) {
		tpool.pool = hts_tpool_init(threads);
		if (tpool.pool) {
			hts_set_opt(in, HTS_OPT_THREAD_POOL, &tpool);
			hts_set_opt(out, HTS_OPT_THREAD_POOL, &tpool);
		}
	}

	sam_hdr_t *hdr = sam_hdr_read(in);
	if (!hdr) {
		std::cerr << "ERROR: cannot read header from bam: " << bamfile << std::endl;
		hts_close(in);
		hts_close(out);
		if (tpool.pool) hts_tpool_destroy(tpool.pool);
		return -1;
	}

	long long rmcnt = 0;
	const int nt = hdr->n_targets;
	const uint8_t *has_rm = has_removed.empty() ? NULL : has_removed.data();
	const bool check_rm = (has_rm != NULL && removed_pairs.size() > 0);
	bool ok = true;

	if (sam_hdr_write(out, hdr) < 0) {
		ok = false;
	}

	const htsFormat *infmt = hts_get_format(in);
	const htsFormat *outfmt = hts_get_format(out);
	if (ok && is_little_endian() && infmt && outfmt &&
	    infmt->format == bam && outfmt->format == bam &&
	    in->fp.bgzf != NULL && out->fp.bgzf != NULL) {
		// Fast path: raw 4 MB buffered BGZF copy of kept BAM records (zero per-read bam_read1/write1 overhead)
		const size_t BUF_SZ = 4u << 20;
		BgzfStreamBuf reader(in->fp.bgzf, BUF_SZ);
		std::vector<uint8_t> outbuf(BUF_SZ);
		size_t outpos = 0;
		BGZF *out_bgzf = out->fp.bgzf;

		while (true) {
			int st = reader.ensure(4, true);
			if (st == 0) {
				break;
			}
			if (st < 0) {
				ok = false;
				break;
			}
			uint32_t bsz = 0;
			std::memcpy(&bsz, reader.ptr(), 4);
			if (bsz < 32) {
				ok = false;
				break;
			}
			const size_t total = 4u + (size_t)bsz;

			if (total <= BUF_SZ) {
				if (reader.ensure(total, false) <= 0) {
					ok = false;
					break;
				}
				const uint8_t *recp = reader.ptr();
				int32_t ctg1 = -1, ctg2 = -1;
				std::memcpy(&ctg1, recp + 4, 4);
				std::memcpy(&ctg2, recp + 24, 4);

				bool drop = false;
				if (check_rm && ctg1 != ctg2 && (unsigned)ctg1 < (unsigned)nt && (unsigned)ctg2 < (unsigned)nt) {
					if (has_rm[ctg1] && has_rm[ctg2] && removed_pairs.contains(pack_pair(ctg1, ctg2))) {
						drop = true;
					}
				}
				if (drop) {
					rmcnt++;
				} else {
					if (outpos + total > BUF_SZ) {
						if (!flush_outbuf(out_bgzf, outbuf, outpos)) {
							ok = false;
							break;
						}
					}
					std::memcpy(outbuf.data() + outpos, recp, total);
					outpos += total;
				}
				reader.advance(total);
			} else {
				// Rare mega-record (> 4 MB): read 36-byte prefix, then stream-skip or stream-copy payload
				if (reader.ensure(36, false) <= 0) {
					ok = false;
					break;
				}
				uint8_t prefix[36];
				std::memcpy(prefix, reader.ptr(), 36);
				reader.advance(36);
				int32_t ctg1 = -1, ctg2 = -1;
				std::memcpy(&ctg1, prefix + 4, 4);
				std::memcpy(&ctg2, prefix + 24, 4);

				bool drop = false;
				if (check_rm && ctg1 != ctg2 && (unsigned)ctg1 < (unsigned)nt && (unsigned)ctg2 < (unsigned)nt) {
					if (has_rm[ctg1] && has_rm[ctg2] && removed_pairs.contains(pack_pair(ctg1, ctg2))) {
						drop = true;
					}
				}
				const size_t payload = (size_t)bsz - 32u;
				if (drop) {
					rmcnt++;
					if (!reader.skip_bytes(payload)) {
						ok = false;
						break;
					}
				} else {
					if (!flush_outbuf(out_bgzf, outbuf, outpos)) {
						ok = false;
						break;
					}
					if (bgzf_write(out_bgzf, prefix, 36) != 36) {
						ok = false;
						break;
					}
					if (!reader.copy_bytes_to(out_bgzf, payload)) {
						ok = false;
						break;
					}
				}
			}
		}

		if (ok && !flush_outbuf(out_bgzf, outbuf, outpos)) {
			ok = false;
		}
	} else if (ok) {
		// Generic fallback for non-BAM or big-endian platforms
		bam1_t *rec = bam_init1();
		int res;
		while ((res = sam_read1(in, hdr, rec)) >= 0) {
			const int ctg1 = rec->core.tid;
			const int ctg2 = rec->core.mtid;
			if (check_rm && ctg1 != ctg2 && (unsigned)ctg1 < (unsigned)nt && (unsigned)ctg2 < (unsigned)nt) {
				if (has_rm[ctg1] && has_rm[ctg2] && removed_pairs.contains(pack_pair(ctg1, ctg2))) {
					rmcnt++;
					continue;
				}
			}
			if (sam_write1(out, hdr, rec) < 0) {
				ok = false;
				break;
			}
		}
		bam_destroy1(rec);
		if (res < -1) {
			ok = false;
		}
	}

	int c1 = hts_close(in);
	int c2 = hts_close(out);
	sam_hdr_destroy(hdr);
	if (tpool.pool) {
		hts_tpool_destroy(tpool.pool);
	}
	if (ok && c1 >= 0 && c2 >= 0) {
		return rmcnt;
	}
	return -1;
}
