"""Integral lattice spanned by the test sections (HNF), its index in Z^1280, and the denominators of the
targets in that lattice: these are the denominators of the coefficients of phi_mu as Z-combinations of
test functions (the change of basis to the HNF basis is unimodular)."""
import pickle, time
from tests import *
import flint
from math import lcm
CONST = Fr(3, 16)
dat = pickle.load(open(f'/home/claude/work/l8_targets_m{M}.pkl', 'rb'))
tg = dat['targets']
cols = pickle.load(open(f'/home/claude/work/l8_tests_m{M}.pkl', 'rb'))['cols']
n = len(REPS); T0 = time.time()
Mt = flint.fmpz_mat([[int(x) for x in c[1]] for c in cols])        # rows = test sections
H = Mt.hnf()
rows = [i for i in range(H.nrows()) if any(int(H[i, j]) for j in range(n))]
B = flint.fmpz_mat([[int(H[i, j]) for j in range(n)] for i in rows])
diag = [int(B[i, i]) for i in range(len(rows))] if len(rows) == n else None
det = 1
for d in diag: det *= abs(d)
def fac(N):
    out = {}; x = N; p_ = 2
    while p_*p_ <= x and p_ < 10**6:
        while x % p_ == 0: out[p_] = out.get(p_, 0)+1; x //= p_
        p_ += 1
    if x > 1: out[x] = out.get(x, 0)+1
    return out
print('m', M, 'HNF rows', len(rows), 'index of the test lattice in Z^n:', fac(det), round(time.time()-T0), 's', flush=True)
keys = [(mu, j) for mu in range(64) for j in range(16) if any(int(vals[mu][j]) for (sc, vals) in tg)]
Tq = flint.fmpq_mat([[flint.fmpq((CONST*tg[i][0]*int(tg[i][1][mu][j])).numerator, (CONST*tg[i][0]*int(tg[i][1][mu][j])).denominator) for i in range(n)] for (mu, j) in keys])
Bq = flint.fmpq_mat(B.tolist())
# coordinates: x B = t  ->  B^T x^T = t^T
X = Bq.transpose().solve(Tq.transpose())
sc = flint.fmpq(scale.numerator, scale.denominator)
allden = 1; permu = {}
for c_, key in enumerate(keys):
    d = 1
    for i in range(n): d = lcm(d, int((X[i, c_]/sc).q))
    permu[key] = d; allden = lcm(allden, d)
print('m', M, 'lcm of denominators of the coefficients of phi_mu (all 64 mu):', fac(allden), round(time.time()-T0), 's')
pickle.dump({'index': det, 'allden': allden, 'permu': permu}, open(f'/home/claude/work/l8_lattice_m{M}.pkl', 'wb'))
