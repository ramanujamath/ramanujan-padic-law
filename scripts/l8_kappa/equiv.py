"""Left equivariance checks: test sections and targets must satisfy F(m(a)k) = chi_v(a) F(k), F(n(b)k) = F(k)."""
import pickle, random
from tests import *
random.seed(3)
dat = pickle.load(open(f'/home/claude/work/l8_tests_m{M}.pkl', 'rb'))
Oe = [(i, j) for i in range(MOD) for j in range(MOD)]
isu = lambda a: ((a[0]*a[0]+a[0]*a[1]-q*a[1]*a[1]) % 2) == 1
def inv(a):
    for b in Oe:
        if mul(a, b) == (1, 0): return b
def chiI(a):  # chi_v on a unit given mod 32: (N a, -2)_2
    n = (a[0]*a[0]+a[0]*a[1]-q*a[1]*a[1]) % 8
    return 1 if n in (1, 3) else -1
def gm(g, h):
    return (add(mul(g[0], h[0]), mul(g[1], h[2])), add(mul(g[0], h[1]), mul(g[1], h[3])),
            add(mul(g[2], h[0]), mul(g[3], h[2])), add(mul(g[2], h[1]), mul(g[3], h[3])))
def Fval(v0, ci, k):
    R11, R01 = act(k, v0)
    return int(Itab[ci, idxI(R01)]) if R11 == (0, 0) else 0
bad = tot = 0
for (v0, ci), col in random.sample(dat['cols'], 40):
    for kk in random.sample(REPS, 20):
        base = Fval(v0, ci, kk)
        a = random.choice([u for u in Oe if isu(u)]); ai = inv(a)
        tot += 1; bad += Fval(v0, ci, gm((a, (0, 0), (0, 0), ai), kk)) != chiI(a)*base
        b = random.choice(Oe)
        tot += 1; bad += Fval(v0, ci, gm(((1, 0), b, (0, 0), (1, 0)), kk)) != base
print('m', M, 'test-section equivariance checks', tot, 'failures', bad)
