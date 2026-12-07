// dumpbam.cpp - dump BAM header contig names and per-record "qname tid mtid".
//
// Output format (tab separated, one record per line):
//   #HDR <contig name>        <- one line per header target, in tid order
//   <qname> <tid> <mtid>      <- one line per alignment record
//
// Build:  g++ -O2 -o dumpbam dumpbam.cpp -I$HTSLIB_DIR/include $HTSLIB_DIR/lib/libhts.a -lz -lpthread
#include <htslib/sam.h>
#include <cstdio>
#include <cstdlib>

int main(int argc, char** argv) {
    if (argc < 2) {
        fprintf(stderr, "usage: %s <in.bam>\n", argv[0]);
        return 2;
    }
    htsFile* in = hts_open(argv[1], "r");
    if (!in) {
        fprintf(stderr, "ERROR: cannot open %s\n", argv[1]);
        return 1;
    }
    sam_hdr_t* hdr = sam_hdr_read(in);
    if (!hdr) {
        fprintf(stderr, "ERROR: cannot read header of %s\n", argv[1]);
        hts_close(in);
        return 1;
    }
    for (int i = 0; i < sam_hdr_nref(hdr); i++) {
        printf("#HDR\t%s\n", sam_hdr_tid2name(hdr, i));
    }
    bam1_t* rec = bam_init1();
    long n = 0;
    int res;
    while ((res = sam_read1(in, hdr, rec)) >= 0) {
        printf("%s\t%d\t%d\n", bam_get_qname(rec), rec->core.tid, rec->core.mtid);
        n++;
    }
    bam_destroy1(rec);
    sam_hdr_destroy(hdr);
    if (hts_close(in) < 0) {
        fprintf(stderr, "ERROR: failed to close %s\n", argv[1]);
        return 1;
    }
    fprintf(stderr, "records=%ld\n", n);
    return (res < -1) ? 1 : 0;
}
