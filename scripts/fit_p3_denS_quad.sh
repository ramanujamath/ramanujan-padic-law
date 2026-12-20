#!/bin/bash
# Round 2 of the four-large-series thread: refit the p^3 law of a quadratic-k series with S = primes of 6*den(z)
# (dilogarithm S-units and first-order logs both restricted to that S), lean mode of scripts/fit_p3q2.py.
# Usage: bash scripts/fit_p3_denS_quad.sh i   (output in $OUT, default /tmp/fit_p3_denS_quad_i.json)
cd "$(dirname "$0")/.."
i=$1
S=$(python3 -c "
import sys;sys.path.insert(0,'scripts')
from anomalous_catalogue import SERIES; import sympy as sp
print(','.join(map(str,sp.primefactors(6*SERIES[$i][1].denominator))))")
LEAN=1 SDSET=$S QBASE=$S QW=400 QU=60 QCAP=40 RATB=4000 RATN=40 PMAX=6000 P3OUT=${OUT:-/tmp/fit_p3_denS_quad_$i.json} \
  python3 scripts/fit_p3q2.py data/anomalous/fit_quadsub_all.json $i
