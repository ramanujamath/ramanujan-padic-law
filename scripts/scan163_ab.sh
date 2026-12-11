#!/bin/bash
# usage: scan_ab.sh starts pairfile   (lines "a b")
N=$1
while read a b; do
  v0=$(python3 -c "print(${SB:-1}*3**$a*185801**3)"); g0=$(python3 -c "print(${SG:-1}*3**$b*185801**2)")
  out=$(TRUEV=$v0 TRUEPART=0 FIXIDX=0 G0VAL=$g0 ONLYMODE=2 ${NORM163:-./norm163} 163 -1 $((a*100+b)) $N 1e-9 4 1e-18 2>&1)
  echo "a=$a b=$b: $(echo "$out" | grep -c cand) cands, best $(echo "$out" | awk '/quad/{print $NF}' | sort -g | head -1)"
  if echo "$out" | grep -q HIT; then echo "$out" | grep -A30 HIT; echo FOUND a=$a b=$b; exit 0; fi
done < $2
