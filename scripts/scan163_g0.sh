#!/bin/bash
# usage: scan_g0.sh sign starts b1 b2 ...   (G(w0) = sign * 3^b * 185801^2)
s=$1; N=$2; shift 2
for b in "$@"; do
  v=$(python3 -c "print($s*3**$b*185801**2)")
  G0VAL=$v ONLYMODE=2 ${NORM163:-./norm163} 163 -1 $((b*17+3)) $N 1e-9 4 1e-18 > /root/scang_${s}_$b.log 2>&1
  echo "sign $s b=$b: $(grep -c cand /root/scang_${s}_$b.log) cands, best $(awk '/quad/{print $NF}' /root/scang_${s}_$b.log | sort -g | head -1) $(grep -m1 HIT /root/scang_${s}_$b.log)"
  grep -q HIT /root/scang_${s}_$b.log && { echo FOUND b=$b; exit 0; }
done
