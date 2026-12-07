#!/usr/bin/env bash
#
# End-to-end test suite for ALLHiC_prune.
#
#   ./tests/run_tests.sh [path/to/ALLHiC_prune] [htslib-prefix]
#
# A synthetic BAM (containing allelic links, non-allelic links, ties, unmapped
# reads and an allele-table row that names a contig absent from the BAM) is
# pruned with the tool and compared record by record against tests/reference.py,
# an independent implementation of the documented pruning rule. Option handling,
# multi-threading, compression levels and error paths are checked as well.
#
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
BIN=${1:-$ROOT/bin/ALLHiC_prune}
HTSLIB_DIR=${2:-${HTSLIB_DIR:-}}
CXX=${CXX:-g++}
TMP=$(mktemp -d "${TMPDIR:-/tmp}/allhic_prune_test.XXXXXX")
trap 'rm -rf "$TMP"' EXIT

fail() { echo "FAIL: $*" >&2; exit 1; }
pass() { echo "  ok: $*"; }

[ -x "$BIN" ] || fail "cannot execute $BIN"
echo "testing: $BIN"

if [ -n "$HTSLIB_DIR" ]; then
    INC="-I$HTSLIB_DIR/include"
    LIB="$HTSLIB_DIR/lib/libhts.a $HTSLIB_DIR/lib/libdeflate.a $HTSLIB_DIR/lib/libbz2.a $HTSLIB_DIR/lib/liblzma.a $HTSLIB_DIR/lib/libz.a -lpthread -lm"
else
    INC="$(pkg-config --cflags htslib 2>/dev/null || true)"
    LIB="$(pkg-config --libs htslib 2>/dev/null || echo -lhts) -lz -lpthread"
fi

echo "[1/8] building test helpers"
# shellcheck disable=SC2086
$CXX -O2 -o "$TMP/maketest" "$ROOT/tests/maketest.cpp" $INC $LIB
# shellcheck disable=SC2086
$CXX -O2 -o "$TMP/dumpbam" "$ROOT/tests/dumpbam.cpp" $INC $LIB
pass "helpers built"

echo "[2/8] generating synthetic input (60 contigs, 20000 reads)"
"$TMP/maketest" "$TMP/in.bam" "$TMP/Allele.ctg.table" 60 20000 12345 2>"$TMP/mk.log"
pass "$(tail -n 1 "$TMP/mk.log")"

echo "[3/8] pruning with default options"
"$BIN" -i "$TMP/Allele.ctg.table" -b "$TMP/in.bam" -o "$TMP/out.bam" > "$TMP/run.log" 2>"$TMP/run.err"
grep -q "^Removed [0-9]\+ reads$" "$TMP/run.log" || fail "unexpected stdout: $(cat "$TMP/run.log")"
REPORTED=$(grep "^Removed [0-9]\+ reads$" "$TMP/run.log" | tr -dc '0-9')
pass "reported $REPORTED removed reads"

echo "[4/8] verifying output record by record against the reference implementation"
"$TMP/dumpbam" "$TMP/in.bam" > "$TMP/in.dump" 2>/dev/null
"$TMP/dumpbam" "$TMP/out.bam" > "$TMP/out.dump" 2>/dev/null
grep -v '^#HDR' "$TMP/in.dump" > "$TMP/in.rec"
grep '^#HDR' "$TMP/in.dump" > "$TMP/in.hdr"
grep '^#HDR' "$TMP/out.dump" > "$TMP/out.hdr"
cmp -s "$TMP/in.hdr" "$TMP/out.hdr" || fail "output header differs from input header"
python3 "$ROOT/tests/reference.py" "$TMP/in.dump" "$TMP/Allele.ctg.table" > "$TMP/expected.rec" 2>"$TMP/ref.log"
grep -v '^#HDR' "$TMP/out.dump" > "$TMP/out.rec"
if ! cmp -s "$TMP/expected.rec" "$TMP/out.rec"; then
    echo "--- first differing lines (expected vs actual) ---" >&2
    diff "$TMP/expected.rec" "$TMP/out.rec" | head -n 20 >&2
    fail "output records differ from the reference implementation"
fi
IN_N=$(wc -l < "$TMP/in.rec")
OUT_N=$(wc -l < "$TMP/out.rec")
[ $((IN_N - OUT_N)) -eq "$REPORTED" ] || fail "reported count $REPORTED != actual $(($IN_N - $OUT_N))"
pass "$IN_N -> $OUT_N records, matches reference"

echo "[5/8] checking that unmapped and singleton reads are preserved"
awk -F'\t' '$2 == -1 || $3 == -1 { print $1 }' "$TMP/in.rec" | sort > "$TMP/unmapped.in"
awk -F'\t' '$2 == -1 || $3 == -1 { print $1 }' "$TMP/out.rec" | sort > "$TMP/unmapped.out"
cmp -s "$TMP/unmapped.in" "$TMP/unmapped.out" || fail "unmapped/singleton reads were modified"
pass "$(wc -l < "$TMP/unmapped.in") unmapped/singleton reads kept"

echo "[6/8] checking determinism across thread counts and compression levels"
for opts in "-t 1" "-t 8" "-t 8 -l 1" "-l 9"; do
    # shellcheck disable=SC2086
    "$BIN" -i "$TMP/Allele.ctg.table" -b "$TMP/in.bam" -o "$TMP/alt.bam" $opts > /dev/null 2>&1
    "$TMP/dumpbam" "$TMP/alt.bam" 2>/dev/null | grep -v '^#HDR' > "$TMP/alt.rec"
    cmp -s "$TMP/out.rec" "$TMP/alt.rec" || fail "output changed with options: $opts"
done
pass "identical records for -t 1 / -t 8 / -t 8 -l 1 / -l 9"

echo "[7/8] checking error handling and usage"
"$BIN" -h | grep -q "Usage:" || fail "-h did not print usage"
if "$BIN" -i "$TMP/Allele.ctg.table" -b "$TMP/does_not_exist.bam" -o "$TMP/x.bam" > /dev/null 2>&1; then
    fail "missing BAM should fail"
fi
if "$BIN" -i "$TMP/does_not_exist.table" -b "$TMP/in.bam" -o "$TMP/x.bam" > /dev/null 2>&1; then
    fail "missing allele table should fail"
fi
if "$BIN" -i "$TMP/Allele.ctg.table" > /dev/null 2>&1; then
    fail "missing -b should fail"
fi
if "$BIN" -i "$TMP/Allele.ctg.table" -b "$TMP/in.bam" -l 99 > /dev/null 2>&1; then
    fail "out-of-range -l should fail"
fi
pass "usage and error paths behave"

echo "[8/8] checking allele-table formatting robustness (CRLF, comments, blank lines, duplicates)"
{
    printf '# comment line\n'
    printf '\n'
    sed 's/$/\r/' "$TMP/Allele.ctg.table"
    printf '\n'
    head -n 1 "$TMP/Allele.ctg.table" | awk -F'\t' '{ printf "%s\t%s\t%s\t%s\t%s\t%s\n", $1, $2, $3, $3, $4, $5 }'
} > "$TMP/table_messy.txt"
"$BIN" -i "$TMP/table_messy.txt" -b "$TMP/in.bam" -o "$TMP/messy.bam" > /dev/null 2>&1
"$TMP/dumpbam" "$TMP/messy.bam" 2>/dev/null | grep -v '^#HDR' > "$TMP/messy.rec"
cmp -s "$TMP/out.rec" "$TMP/messy.rec" || fail "CRLF/comments/duplicate contigs changed the result"
pass "CRLF line endings, comment/blank lines and repeated contigs handled"

echo
echo "ALL TESTS PASSED"
