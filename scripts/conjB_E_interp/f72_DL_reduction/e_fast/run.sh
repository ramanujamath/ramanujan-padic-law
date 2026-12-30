#!/bin/sh
# Builds rp_check.c and checks the R_p congruence of cor:eR at every prime 11 <= p < HI (default 10^6), in chunks,
# printing the count per chunk and the wall time.  Output: data/anomalous/outside/f72_e_Rp_fast.txt
# Cost (4 cores, 2026-12-30): 10^5 in 5 s, 10^6 in 7.7 min, 2*10^6 in 29 min; grows a bit faster than (HI/10^6)^2.
set -e
HI=${1:-1000000}
D=$(cd "$(dirname "$0")" && pwd)
gcc -O3 -march=native -fopenmp -o /tmp/rp_check "$D/rp_check.c"
lo=11
for hi in 100000 300000 600000 1000000 1500000 2000000 3000000; do
  [ $lo -ge $HI ] && break
  [ $hi -gt $HI ] && hi=$HI
  s=$(date +%s); /tmp/rp_check $lo $hi; echo "  wall $(( $(date +%s) - s )) s"
  lo=$hi
done
