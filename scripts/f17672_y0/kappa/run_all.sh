#!/bin/sh
# Local matching for the (17,6,72) cycle z=-1/39168 at 3 and at the split prime 2 (rem:f72split2, prop:f72kappa2).
# Run from this directory; writes ../../../data/anomalous/families/f17672_y0/kappa_p{2,3}.txt
OUT=../../../data/anomalous/families/f17672_y0
{ python3 kappa_p3.py; CS=1/3 python3 kappa_p3.py | tail -1; } > $OUT/kappa_p3.txt
{ python3 lat2.py; python3 weil2.py; python3 weil2_test.py; python3 targets2.py; python3 equiv2.py; python3 rank2.py 1 4 200;
  for o in 1 -1; do for p in 1 -1; do for c in 6 3/4; do ORIENT=$o PSI=$p CONST=$c NT=400 python3 solve2.py; done; done; done;
  python3 brute2.py; } > $OUT/kappa_p2.txt 2>&1
