#!/bin/sh
# Master verification runner for coleman-qball-stability-paper.
# Usage:
#   sh code/run_all.sh [build_dir]
#   sh code/run_all.sh --cert <sweep_1|sweep_2|sweep_3|points|brackets|thinwall> <out_dir>
set -eu

CODE_DIR=$(CDPATH= cd -- "$(dirname "$0")" && pwd)
PAPER_DIR=$(CDPATH= cd -- "$CODE_DIR/.." && pwd)
FLAGS="-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin"

if [ "${1:-}" = "--cert" ]; then
  CERT="${2:?certificate name}"
  OUT="${3:?output dir}"
  mkdir -p "$OUT"
  case "$CERT" in
    sweep_1)
      gcc $FLAGS -O2 -o "$OUT/qball_O2" "$CODE_DIR/qball_cert.c"
      "$OUT/qball_O2" sweep 0 0.4 > "$OUT/sweep_1.txt"
      ;;
    sweep_2)
      gcc $FLAGS -O2 -o "$OUT/qball_O2" "$CODE_DIR/qball_cert.c"
      "$OUT/qball_O2" sweep 0.4 0.70 > "$OUT/sweep_2.txt"
      ;;
    sweep_3)
      # upper end: the double just above 0.7311
      gcc $FLAGS -O2 -o "$OUT/qball_O2" "$CODE_DIR/qball_cert.c"
      "$OUT/qball_O2" sweep 0.70 0x1.7652bd3c36114p-1 > "$OUT/sweep_3.txt"
      ;;
    points)
      gcc $FLAGS -O2 -o "$OUT/qball_O2" "$CODE_DIR/qball_cert.c"
      "$OUT/qball_O2" point 0 0.05 0.1 0.15 0.2 0.3 0.5 0.6 0.7 > "$OUT/points.txt"
      ;;
    brackets)
      gcc $FLAGS -O2 -o "$OUT/qball_O2" "$CODE_DIR/qball_cert.c"
      "$OUT/qball_O2" bracket 3/4 4/5 9/10 1/1 3/2 2/1 5/1 10/1 1/0 > "$OUT/brackets.txt"
      ;;
    thinwall)
      gcc $FLAGS -O2 -o "$OUT/thin_O2" "$CODE_DIR/thinwall_cert.c"
      "$OUT/thin_O2" > "$OUT/thinwall.txt"
      ;;
    *)
      echo "unknown cert: $CERT" >&2
      exit 2
      ;;
  esac
  exit 0
fi

CLEAN_BUILD=0
if [ $# -ge 1 ]; then
  D="$1"
  mkdir -p "$D"
else
  D="$PAPER_DIR/.run_all_build"
  rm -rf "$D"
  mkdir -p "$D"
  CLEAN_BUILD=1
fi
cleanup() {
  if [ "$CLEAN_BUILD" -eq 1 ]; then
    rm -rf "$D"
  fi
}
trap cleanup EXIT

echo "=== 1. C99 certificates (-O2 and -O0, FMA=0, -O0 == -O2 byte-identical) ==="
sh "$CODE_DIR/replay.sh" "$D"

for f in sweep_1 sweep_2 sweep_3 points brackets thinwall; do
  a=$(sha256sum < "$D/${f}_O2.txt" | cut -c1-64)
  b=$(sha256sum < "$D/${f}_O0.txt" | cut -c1-64)
  [ "$a" = "$b" ] || { echo "FAIL: $f O0 and O2 digests differ" >&2; exit 1; }
  r=$(sha256sum < "$PAPER_DIR/results/${f}.txt" | cut -c1-64)
  [ "$a" = "$r" ] || { echo "FAIL: $f differs from results/${f}.txt ($a vs $r)" >&2; exit 1; }
  echo "OK $f: -O0 == -O2 == results/${f}.txt ($a)"
done

echo "=== 2. Sabotage tests (each fault paired with a passing unmutated control) ==="
SAB="$D/sabotage"
mkdir -p "$SAB/res" "$SAB/res_ctl" "$SAB/res_br"
cp "$CODE_DIR/iv.h" "$SAB/iv.h"
die() { echo "SABOTAGE FAIL: $*" >&2; exit 1; }
# mutate <sed expression> <source> <mutant>: the mutant must really differ
mutate() {
  sed "$1" "$CODE_DIR/$2" > "$SAB/$3"
  if cmp -s "$CODE_DIR/$2" "$SAB/$3"; then die "$3: the sed pattern changed nothing"; fi
}
build() { gcc $FLAGS -O2 -I"$CODE_DIR" -o "$SAB/$1" "$2"; }
# rejects <wanted exit status> <log> <command...>
rejects() {
  want="$1"; log="$2"; shift 2; rc=0
  "$@" > "$SAB/$log" 2>&1 || rc=$?
  [ "$rc" -eq "$want" ] || die "$log: exit status $rc, expected $want"
}
gate() { grep -q "$1" "$SAB/$2" || die "$2: the named gate '$1' is missing"; }

build thin_ctl "$CODE_DIR/thinwall_cert.c"
"$SAB/thin_ctl" > "$SAB/thin_ctl.out" || die "unmutated thinwall control failed"
gate '^THINWALL OK' thin_ctl.out
build qball_ctl "$CODE_DIR/qball_cert.c"

# A: claim the invalid gap LAM = 11/20. Gate: positivity of the supersolution.
mutate 's/#define LAMN 9/#define LAMN 11/' thinwall_cert.c thin_sab1.c
build thin_sab1 "$SAB/thin_sab1.c"
rejects 1 thin_sab1.out "$SAB/thin_sab1"
gate '^super: LAM=11/20 .* FAIL$' thin_sab1.out
echo "SABOTAGE OK A: LAMN=11 rejected at the supersolution gate; control passed"

# B: extend eps0 to 0.030. Gate: the last eps cell (the supersolution still holds).
mutate 's/double eps0=0x1\.374bc6a7ef9dcp-6,/double eps0=0.030,/' thinwall_cert.c thin_sab2.c
build thin_sab2 "$SAB/thin_sab2.c"
rejects 1 thin_sab2.out "$SAB/thin_sab2"
gate '^super: .* OK$' thin_sab2.out
gate '^cell 18 FAIL$' thin_sab2.out
echo "SABOTAGE OK B: eps0=0.030 rejected at thinwall cell 18; control passed"

# C1: a parameter fault, not a code fault. The unmutated program is run beyond
# its range and must stop at the Newton-Kantorovich gate; the control is the
# same program inside the range.
QDEBUG=1 "$SAB/qball_ctl" sweep 0.7300 0.7301 > "$SAB/qball_in.out" || die "in-range sweep control failed"
gate '^SWEEP OK' qball_in.out
rejects 4 qball_oob.out env QDEBUG=1 "$SAB/qball_ctl" sweep 0.74 0.745
gate '^NK ' qball_oob.out
gate '^STUCK at' qball_oob.out
echo "SABOTAGE OK C1: sweep [0.74,0.745] stops at the NK gate; in-range control passed"

# C2: raise the radial gap threshold above what the program can certify.
"$SAB/qball_ctl" sweep 0.70 0.7005 > "$SAB/qball_c2ctl.out" || die "unmutated C2 control failed"
gate '^SWEEP OK' qball_c2ctl.out
mutate 's/(-lam2+L)>0\.749))/(-lam2+L)>0.751))/' qball_cert.c qball_gap.c
build qball_gap "$SAB/qball_gap.c"
rejects 4 qball_gap.out env QDEBUG=1 "$SAB/qball_gap" sweep 0.70 0.7005
gate '^gap lam2=' qball_gap.out
gate '^STUCK at' qball_gap.out
echo "SABOTAGE OK C2: gap threshold 0.751 rejected at the gap gate; control passed"

# D: impossible Newton-Kantorovich threshold K*L <= 0.
"$SAB/qball_ctl" point 0.5 > "$SAB/qball_dctl.out" || die "unmutated point control failed"
gate '^point 0x1p-1 mu=' qball_dctl.out
mutate 's/if(!(K\*L<=0\.5))/if(!(K*L<=0.0))/' qball_cert.c qball_nk.c
build qball_nk "$SAB/qball_nk.c"
rejects 4 qball_nk.out env QDEBUG=1 "$SAB/qball_nk" point 0.5
gate '^NK ' qball_nk.out
gate '^point 0x1p-1 FAILED' qball_nk.out
echo "SABOTAGE OK D: K*L<=0 rejected at the NK gate; control passed"

# E: mpcheck.py on tampered results, one file at a time.
cp "$PAPER_DIR/results/points.txt" "$PAPER_DIR/results/brackets.txt" "$SAB/res_ctl/"
python3 "$CODE_DIR/mpcheck.py" "$SAB/res_ctl" points bracketsC bracketsA > "$SAB/mp_ctl.out" 2>&1 || die "mpcheck control failed to run"
gate 'points bracketsC bracketsA: [1-9][0-9]* tests, 0 violations$' mp_ctl.out
sed 's/P=\[0x1\./P=[0x2./' "$PAPER_DIR/results/points.txt" > "$SAB/res/points.txt"
if cmp -s "$PAPER_DIR/results/points.txt" "$SAB/res/points.txt"; then die "points.txt not tampered"; fi
python3 "$CODE_DIR/mpcheck.py" "$SAB/res" points > "$SAB/mp_pts.out" 2>&1 || true
gate '^VIOLATION point ' mp_pts.out
sed 's/omega=\[0x1\./omega=[0x1.f/' "$PAPER_DIR/results/brackets.txt" > "$SAB/res_br/brackets.txt"
if cmp -s "$PAPER_DIR/results/brackets.txt" "$SAB/res_br/brackets.txt"; then die "brackets.txt not tampered"; fi
python3 "$CODE_DIR/mpcheck.py" "$SAB/res_br" bracketsC bracketsA > "$SAB/mp_br.out" 2>&1 || true
gate '^VIOLATION crit ' mp_br.out
gate '^VIOLATION abs ' mp_br.out
echo "SABOTAGE OK E: mpcheck flags tampered points and brackets; untampered control has 0 violations"

echo "=== 3. Independent mpmath/SciPy crosscheck ==="
python3 "$CODE_DIR/mpcheck.py" "$PAPER_DIR/results" > "$D/mpcheck.out"
tail -n 1 "$D/mpcheck.out"
grep -q " tests, 0 violations$" "$D/mpcheck.out" || { echo "FAIL: mpcheck reported violations" >&2; exit 1; }

echo "=== 4. SHA256SUMS verification ==="
(cd "$PAPER_DIR/results" && sha256sum -c SHA256SUMS)
echo "RUN_ALL OK"
