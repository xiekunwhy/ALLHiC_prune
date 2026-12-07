#include <iostream>
#include <string>
#include <cstring>
#include <cstdlib>
#include <chrono>
#include "Prune.h"

using namespace std;

static void usage(const char* prog) {
	cout << "************************************************************************\n";
	cout << "    Usage: " << prog << " -i Allele.ctg.table -b sorted.bam [-o pruning.bam] [-t 4] [-l -1]\n";
	cout << "      -h : help and usage.\n";
	cout << "      -i : Allele.ctg.table        [required]\n";
	cout << "      -b : sorted.bam              [required]\n";
	cout << "      -o : output bam file         [default: pruning.bam]\n";
	cout << "      -t : threads for BAM I/O     [default: 4]\n";
	cout << "      -l : output BAM comp level   [0-9, default: -1 (htslib default 6)]\n";
	cout << "************************************************************************\n";
}

int main(int argc, char* argv[]) {
	string bamfile;
	string table;
	string outbam = "pruning.bam";
	int threads = 4;
	int comp_level = -1;

	for (int i = 1; i < argc; i++) {
		if (strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) {
			usage(argv[0]);
			return 0;
		} else if (strcmp(argv[i], "-i") == 0 && i + 1 < argc) {
			table = argv[++i];
		} else if (strcmp(argv[i], "-b") == 0 && i + 1 < argc) {
			bamfile = argv[++i];
		} else if (strcmp(argv[i], "-o") == 0 && i + 1 < argc) {
			outbam = argv[++i];
		} else if (strcmp(argv[i], "-t") == 0 && i + 1 < argc) {
			threads = atoi(argv[++i]);
			if (threads < 1) threads = 1;
		} else if (strcmp(argv[i], "-l") == 0 && i + 1 < argc) {
			comp_level = atoi(argv[++i]);
			if (comp_level < -1 || comp_level > 9) {
				cerr << "ERROR: -l compression level must be in [-1, 9], got: " << comp_level << endl;
				return 1;
			}
		} else {
			cerr << "ERROR: unknown or incomplete option: " << argv[i] << endl;
			usage(argv[0]);
			return 1;
		}
	}

	if (bamfile.empty() || table.empty()) {
		usage(argv[0]);
		return 1;
	}

	auto startt = chrono::steady_clock::now();
	Prune prune;
	prune.SetParameter(bamfile, table, outbam, threads, comp_level);
	cout << "Getting contig pairs" << endl;
	if (!prune.GeneratePairsAndCtgs()) {
		cerr << "ERROR: failed in GeneratePairsAndCtgs()" << endl;
		return 1;
	}
	cout << "Generating remove reads" << endl;
	if (!prune.GenerateRemovedb()) {
		cerr << "ERROR: failed in GenerateRemovedb()" << endl;
		return 1;
	}
	cout << "Creating pruned bam file: " << outbam << endl;
	long long rmcnt = prune.CreatePrunedBam();
	if (rmcnt < 0) {
		cerr << "ERROR: failed in CreatePrunedBam()" << endl;
		return 1;
	}
	cout << "Removed " << rmcnt << " reads" << endl;

	auto endt = chrono::steady_clock::now();
	double elapsed = chrono::duration<double>(endt - startt).count();
	cout << "use time: " << elapsed << "s\n";
	return 0;
}
