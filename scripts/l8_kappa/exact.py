"""Exact solution: a basis of 1280 test sections (pivots mod p), then A0 Y = T over Q (python-flint);
report the denominators of Y (coefficients of phi_mu in the test functions), per class mu."""
import pickle, time, sys
from tests import *
import flint
CONST = Fr(3, 16)
dat = pickle.load(open(f'/home/claude/work/l8_targets_m{M}.pkl', 'rb'))
tg = dat['targets']
cols = pickle.load(open(f'/home/claude/work/l8_tests_m{M}.pkl', 'rb'))['cols']
p = 2**31-1
n = len(REPS)
# pivot columns mod p, greedy
T0 = time.time()
Am = flint.nmod_mat([[int(c[1][i]) % p for c in cols] for i in range(n)], p)
R, rk = Am.rref()
piv = []; r = 0
for j in range(len(cols)):
    if r < rk and int(R[r, j]) != 0: piv.append(j); r += 1
assert len(piv) == n, (len(piv), n)
A0 = flint.fmpq_mat([[int(cols[j][1][i]) for j in piv] for i in range(n)])
print('pivots', len(piv), round(time.time()-T0), 's', flush=True)
keys = [(mu, j) for mu in range(64) for j in range(16) if any(int(vals[mu][j]) for (sc, vals) in tg)]
# integer test matrix entries times 'scale' give F values; targets are CONST*sc*int
Tq = flint.fmpq_mat([[flint.fmpq((CONST*tg[i][0]*int(tg[i][1][mu][j])).numerator, (CONST*tg[i][0]*int(tg[i][1][mu][j])).denominator) for (mu, j) in keys] for i in range(n)])
Y = A0.solve(Tq)       # A0 * Y = T, A0 integer (= F/scale)
print('solved', round(time.time()-T0), 's', flush=True)
# actual coefficients: F = scale * A0, so coefficient = Y / scale
sc = flint.fmpq(scale.numerator, scale.denominator)
from math import lcm
dens = {}
for c_, (mu, j) in enumerate(keys):
    d = 1
    for i in range(n):
        y = Y[i, c_]/sc
        d = lcm(d, int(y.q))
    dens[(mu, j)] = d
allden = 1
for v in dens.values(): allden = lcm(allden, v)
def fac(N):
    out = {}; x = N; p_ = 2
    while p_*p_ <= x:
        while x % p_ == 0: out[p_] = out.get(p_, 0)+1; x //= p_
        p_ += 1
    if x > 1: out[x] = out.get(x, 0)+1
    return out
print('m', M, 'lcm of coefficient denominators over all mu and cyclotomic coordinates:', allden, fac(allden) if allden < 10**30 else ('digits', len(str(allden))))
supp = sorted(set(mu for (mu, j) in keys))
print('classes with nonzero target:', supp)
pickle.dump({'piv': piv, 'dens': dens, 'allden': allden}, open(f'/home/claude/work/l8_exact_m{M}.pkl', 'wb'))
