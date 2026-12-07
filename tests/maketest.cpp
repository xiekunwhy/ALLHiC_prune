// maketest.cpp - generate a synthetic BAM + Allele.ctg.table for ALLHiC_prune tests.
//
// usage: maketest <out.bam> <out.table> <n_contigs> <n_reads> [seed]
//
// The BAM contains:
//   * paired reads between random contig pairs (with occasional mates on the same contig)
//   * unmapped reads (tid = mtid = -1) and reads with unmapped mate (mtid = -1)
//   * several consecutive reads per contig pair, to exercise run-length counting
// The allele table contains allelic rows of three members each, plus one row that
// references a contig that is absent from the BAM header (regression case).
#include <htslib/sam.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

int main(int argc, char** argv) {
    if (argc < 5) {
        fprintf(stderr, "usage: %s <out.bam> <out.table> <n_contigs> <n_reads> [seed]\n", argv[0]);
        return 2;
    }
    const char* outbam = argv[1];
    const char* outtable = argv[2];
    const int n_ctg = atoi(argv[3]);
    const int n_reads = atoi(argv[4]);
    const unsigned seed = (argc > 5) ? (unsigned)atoi(argv[5]) : 42;
    srand(seed);

    std::vector<std::string> names;
    char buf[128];
    for (int i = 0; i < n_ctg; i++) {
        snprintf(buf, sizeof(buf), "ctg%03d", i);
        names.push_back(buf);
    }

    sam_hdr_t* hdr = sam_hdr_init();
    if (!hdr) {
        fprintf(stderr, "ERROR: cannot create header\n");
        return 1;
    }
    for (int i = 0; i < n_ctg; i++) {
        snprintf(buf, sizeof(buf), "%d", 100000);
        if (sam_hdr_add_line(hdr, "SQ", "SN", names[i].c_str(), "LN", buf, NULL) < 0) {
            fprintf(stderr, "ERROR: cannot add contig\n");
            return 1;
        }
    }

    htsFile* out = hts_open(outbam, "wb");
    if (!out) {
        fprintf(stderr, "ERROR: cannot open %s for writing\n", outbam);
        return 1;
    }
    if (sam_hdr_write(out, hdr) < 0) {
        fprintf(stderr, "ERROR: cannot write header\n");
        return 1;
    }

    bam1_t* rec = bam_init1();
    int written = 0;
    int ridx = 0;
    while (written < n_reads) {
        int run = 1 + rand() % 7;
        int kind = rand() % 100;
        int t1, t2;
        if (kind < 3) {                       // fully unmapped read pair
            t1 = -1;
            t2 = -1;
        } else if (kind < 5) {                // mapped read, unmapped mate
            t1 = rand() % n_ctg;
            t2 = -1;
        } else {
            t1 = rand() % n_ctg;
            if (rand() % 4 != 0) {            // bias towards neighbouring contigs
                t2 = (t1 + (rand() % 5)) % n_ctg;
            } else {
                t2 = rand() % n_ctg;
            }
        }
        for (int r = 0; r < run && written < n_reads; r++, written++) {
            snprintf(buf, sizeof(buf), "rd%07d", ridx++);
            uint16_t flag = (t1 < 0) ? 4 : 0;
            const char* qname = buf;
            const hts_pos_t pos = (t1 < 0) ? -1 : (hts_pos_t)(100 + r);
            const hts_pos_t mpos = (t2 < 0) ? -1 : (hts_pos_t)(200 + r);
            if (bam_set1(rec, strlen(qname), qname, flag,
                         t1, pos, 60,
                         0, NULL,
                         t2, mpos, 0,
                         0, NULL, NULL, 0) < 0) {
                fprintf(stderr, "ERROR: bam_set1 failed\n");
                return 1;
            }
            if (sam_write1(out, hdr, rec) < 0) {
                fprintf(stderr, "ERROR: sam_write1 failed\n");
                return 1;
            }
        }
    }
    bam_destroy1(rec);
    sam_hdr_destroy(hdr);
    if (hts_close(out) < 0) {
        fprintf(stderr, "ERROR: failed to close %s\n", outbam);
        return 1;
    }

    FILE* f = fopen(outtable, "w");
    if (!f) {
        fprintf(stderr, "ERROR: cannot open %s for writing\n", outtable);
        return 1;
    }
    int gid = 0;
    for (int i = 0; i + 3 < n_ctg; i += 4) {
        fprintf(f, "g%d\tgene%d\t%s\t%s\t%s\n", gid, gid,
                names[i].c_str(), names[i + 1].c_str(), names[i + 2].c_str());
        gid++;
    }
    // row containing a contig that is not present in the BAM header
    fprintf(f, "g_missing\tgene_missing\t%s\tcontig_absent_from_bam\t%s\n",
            names[0].c_str(), names[1].c_str());
    fclose(f);

    fprintf(stderr, "wrote %d reads on %d contigs -> %s | %s\n", written, n_ctg, outbam, outtable);
    return 0;
}
