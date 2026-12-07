#pragma once
#ifndef __PRUNE_H__
#define __PRUNE_H__
#include <cstdint>
#include <iostream>
#include <fstream>
#include <unordered_map>
#include <vector>
#include <string>
#include <cstring>

struct AdjEdge {
	int32_t nbr;
	int64_t cnt;
};

class PairHashSet {
private:
	static constexpr uint64_t EMPTY_KEY = ~0ULL;
	std::vector<uint64_t> keys;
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
		std::vector<uint64_t> new_keys(new_cap, EMPTY_KEY);
		size_t new_mask = new_cap - 1;
		for (size_t i = 0; i < keys.size(); i++) {
			uint64_t k = keys[i];
			if (k != EMPTY_KEY) {
				size_t idx = (size_t)hash_u64(k) & new_mask;
				while (new_keys[idx] != EMPTY_KEY) {
					idx = (idx + 1) & new_mask;
				}
				new_keys[idx] = k;
			}
		}
		keys.swap(new_keys);
		mask = new_mask;
	}

public:
	PairHashSet() : mask(0), count(0) {}

	void clear() {
		keys.clear();
		mask = 0;
		count = 0;
	}

	void reserve(size_t expected) {
		size_t cap = 1024;
		while (cap * 6 < expected * 10) {
			cap <<= 1;
		}
		if (cap > keys.size()) {
			rehash(cap);
		}
	}

	inline void insert(uint64_t key) {
		if (keys.empty()) {
			rehash(1024);
		} else if ((count + 1) * 10 >= keys.size() * 6) {
			rehash(keys.size() << 1);
		}
		size_t idx = (size_t)hash_u64(key) & mask;
		while (true) {
			uint64_t k = keys[idx];
			if (k == key) {
				return;
			}
			if (k == EMPTY_KEY) {
				keys[idx] = key;
				count++;
				return;
			}
			idx = (idx + 1) & mask;
		}
	}

	inline bool contains(uint64_t key) const {
		if (count == 0) {
			return false;
		}
		size_t idx = (size_t)hash_u64(key) & mask;
		while (true) {
			uint64_t k = keys[idx];
			if (k == key) {
				return true;
			}
			if (k == EMPTY_KEY) {
				return false;
			}
			idx = (idx + 1) & mask;
		}
	}

	size_t size() const { return count; }
};

class Prune {
private:
	std::string bamfile;
	std::string table;
	std::string outbam;
	int threads;
	int comp_level;
	int n_targets;

	std::unordered_map<std::string, int> ctgidxdb;
	std::vector<size_t> adj_off;
	std::vector<AdjEdge> adj_edges;
	PairHashSet removed_pairs;
	std::vector<uint8_t> has_removed;

	static inline uint64_t pack_pair(int a, int b) {
		uint32_t lo = (a < b) ? (uint32_t)a : (uint32_t)b;
		uint32_t hi = (a < b) ? (uint32_t)b : (uint32_t)a;
		return ((uint64_t)lo << 32) | (uint64_t)hi;
	}

public:
	Prune();
	Prune(std::string bamfile, std::string table, std::string outbam = "pruning.bam", int threads = 4, int comp_level = -1);
	~Prune();
	void SetParameter(std::string bamfile, std::string table, std::string outbam = "pruning.bam", int threads = 4, int comp_level = -1);
	bool GeneratePairsAndCtgs();
	bool GenerateRemovedb();
	long long CreatePrunedBam();
};

#endif
