#!/usr/bin/env python3
"""Independent reference implementation of the ALLHiC_prune pruning rule.

Input
  argv[1]  dump of the *input* BAM produced by tests/dumpbam.cpp
           ("#HDR\t<contig>" lines in tid order, then "<qname>\t<tid>\t<mtid>")
  argv[2]  Allele.ctg.table

Output
  stdout   dump of the records that survive pruning, in input order
           ("<qname>\t<tid>\t<mtid>")

The rule implemented here is the documented semantics of the tool:
  1. Every contig seen in the BAM (as tid or as a valid mtid) gets a name -> tid entry.
  2. Links are counted per unordered contig pair, self links excluded.
  3. For each allele-table row (>= 4 tab fields, contigs from the 3rd field on,
     duplicates and contigs absent from the BAM are skipped):
       a. every intra-row (allelic) pair is pruned;
       b. for every external contig linked to any row member, only the row member
          with the highest link count is kept; ties keep the member seen first,
          which is why row order matters.
  4. A record is dropped when its contig pair was pruned.
"""
import sys
from collections import Counter, defaultdict


def load_dump(path):
    names, rows = [], []
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith("#HDR\t"):
                names.append(line.split("\t", 1)[1])
            elif line:
                qname, tid, mtid = line.split("\t")
                rows.append((qname, int(tid), int(mtid)))
    return names, rows


def pair_key(a, b):
    return (a, b) if a < b else (b, a)


def main():
    if len(sys.argv) != 3:
        sys.stderr.write("usage: reference.py <bam.dump> <Allele.ctg.table>\n")
        return 2
    bam_dump, table_path = sys.argv[1], sys.argv[2]
    names, rows = load_dump(bam_dump)
    n_targets = len(names)

    def valid(tid):
        return 0 <= tid < n_targets

    seen = set()
    counts = Counter()
    for _qname, tid, mtid in rows:
        if not valid(tid) or not valid(mtid):
            continue
        seen.add(tid)
        if tid == mtid:
            continue
        seen.add(mtid)
        counts[pair_key(tid, mtid)] += 1

    ctg_index = {names[tid]: tid for tid in seen}
    adj = defaultdict(list)
    for (a, b), count in counts.items():
        adj[a].append((b, count))
        adj[b].append((a, count))

    removed = set()
    with open(table_path) as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            fields = [f for f in line.split("\t") if f != ""]
            if len(fields) <= 3:
                continue
            row, row_set = [], set()
            for name in fields[2:]:
                tid = ctg_index.get(name)
                if tid is None or tid in row_set:
                    continue
                row_set.add(tid)
                row.append(tid)
            if len(row) < 2:
                continue
            for i in range(len(row)):
                for j in range(i + 1, len(row)):
                    removed.add(pair_key(row[i], row[j]))
            retain = {}
            for ctg1 in row:
                for ctg2, count in adj.get(ctg1, ()):
                    if ctg2 in row_set:
                        continue
                    if ctg2 not in retain:
                        retain[ctg2] = (ctg1, count)
                    elif count > retain[ctg2][1]:
                        removed.add(pair_key(retain[ctg2][0], ctg2))
                        retain[ctg2] = (ctg1, count)
                    else:
                        removed.add(pair_key(ctg1, ctg2))

    kept = 0
    out = sys.stdout
    for qname, tid, mtid in rows:
        if valid(tid) and valid(mtid) and tid != mtid and pair_key(tid, mtid) in removed:
            continue
        out.write("%s\t%d\t%d\n" % (qname, tid, mtid))
        kept += 1
    sys.stderr.write("reference: %d records in, %d removed, %d kept\n"
                     % (len(rows), len(rows) - kept, kept))
    return 0


if __name__ == "__main__":
    sys.exit(main())
