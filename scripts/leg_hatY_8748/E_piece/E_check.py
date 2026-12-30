# Recheck of the fitted law for E = (g(0)-T_1)/p of Observation obs:leg8748split, T_1 computed from the companion.
import sys
from common import *
pr = list(primerange(13, int(sys.argv[1]) if len(sys.argv) > 1 else 400))
bad = [p for p in pr if E_val(p) != E_law(p)]
print(f'E law (180E == 216q2+432q3-388q2^2+864q3^2-492q2q3-20Li(-2)+171chiL+Phi5): {len(pr)-len(bad)}/{len(pr)} primes 13<=p<{pr[-1]+1}, failures {bad}')
