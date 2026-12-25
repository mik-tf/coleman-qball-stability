#!/bin/sh
# Rebuild and rerun the interval certificate.  Usage: sh replay.sh <existing build directory>
# Two processes at a time, about half an hour in total on a shared 8-core machine.
set -eu
D="${1:?build directory}"; cd "$(dirname "$0")"
F="-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin"
for O in 2 0; do
  gcc $F -O$O -o "$D/qball_O$O" qball_cert.c
  gcc $F -O$O -o "$D/thin_O$O" thinwall_cert.c
  for b in qball thin; do
    objdump -d --no-show-raw-insn "$D/${b}_O$O" > "$D/dis_${b}_O$O"
    c() { grep -cE "$1" "$D/dis_${b}_O$O" || true; }
    echo "$b O$O: fma $(c 'vfn?m(add|sub)') hwsqrt $(c 'v?sqrt[sp][sd]') x87 $(c '[[:space:]]f(ld|st|add|mul|sub|div|ild|ist|sqrt|xch)') libm $(ldd "$D/${b}_O$O" | grep -c libm || true)"
  done
done
small() { # O-level
  q="$D/qball_O$1"
  "$q" sweep 0 0.4 > "$D/sweep_1_O$1.txt"
  "$q" sweep 0.4 0.70 > "$D/sweep_2_O$1.txt"
  "$q" point 0 0.05 0.1 0.15 0.2 0.3 0.5 0.6 0.7 > "$D/points_O$1.txt"
  "$q" bracket 3/4 4/5 9/10 1/1 3/2 2/1 5/1 10/1 1/0 > "$D/brackets_O$1.txt"
  "$D/thin_O$1" > "$D/thinwall_O$1.txt"
}
# upper end: the double just above 0.7311 (the literal 0.7311 rounds below it)
large() { "$D/qball_O$1" sweep 0.70 0x1.7652bd3c36114p-1 > "$D/sweep_3_O$1.txt"; }
{ small 2; large 2; large 0; } & P2=$!
small 0 & P0=$!
wait $P2; wait $P0
for f in sweep_1 sweep_2 sweep_3 points brackets thinwall; do
  a=$(sha256sum < "$D/${f}_O2.txt" | cut -c1-64); b=$(sha256sum < "$D/${f}_O0.txt" | cut -c1-64)
  [ "$a" = "$b" ] || { echo "$f: O0 and O2 differ"; exit 1; }
  echo "$f: -O0 == -O2, byte-identical, SHA-256 $a"
  tail -n 1 "$D/${f}_O2.txt"
done
