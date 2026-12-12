#!/bin/bash
# usage: scan_ab.sh starts pairfile   (lines "a b")
N=$1
while read a b; do
  v0=$(python3 -c "print(${SB:-1}*3**$a*2413**3)"); g0=$(python3 -c "print(${SG:-1}*3**$b*2413**2)")
  out=$(TRUEV=$v0 TRUEPART=0 FIXIDX=0 G0VAL=$g0 INTERLACE=1 STRUCTC=1 ROOTPARAM=2 RITER=40 ${NORM163:-./norm163} 163 -1 $((a*100+b+${SEEDOFF:-0})) $N 1e-9 0 1e-40 2>&1)
  echo "a=$a b=$b: $(echo "$out" | grep -c cand) cands, best $(echo "$out" | awk '/quad/{print $NF}' | sort -g | head -1)"
  if echo "$out" | grep -q HIT; then echo "$out" | grep -A30 HIT; echo FOUND a=$a b=$b; exit 0; fi
done < $2
