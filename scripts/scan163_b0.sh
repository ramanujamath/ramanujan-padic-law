#!/bin/bash
# usage: scan_b0b.sh sign starts a1 a2 ...
s=$1; N=$2; shift 2
P3=$(python3 -c "print(185801**3)")
for a in "$@"; do
  v=$(python3 -c "print($s*3**$a*$P3)")
  TRUEV=$v TRUEPART=0 FIXIDX=0 ONLYMODE=2 ${NORM163:-./norm163} 163 -1 $((a*13+5)) $N 1e-9 4 1e-18 > /root/scanb_${s}_$a.log 2>&1
  echo "sign $s a=$a: $(grep -c cand /root/scanb_${s}_$a.log) cands, best $(awk '/quad/{print $NF}' /root/scanb_${s}_$a.log | sort -g | head -1) $(grep -m1 HIT /root/scanb_${s}_$a.log)"
  grep -q HIT /root/scanb_${s}_$a.log && { echo FOUND a=$a; exit 0; }
done
