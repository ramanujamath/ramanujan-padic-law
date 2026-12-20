"""Explicit matching sections at p=2: choose 384 independent test sections, solve exactly for each target component,
and report the 2-power denominators (prop:L8kappa2)."""
import os, sys, time, random, numpy as np, itertools
os.environ.setdefault('ELEV', '4')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tests import *
import targets as T
from fractions import Fraction as Fr
t0 = time.time()
random.seed(int(os.environ.get('SEED', '11')))
reps = coset_reps(); nr = len(reps)
NC = int(os.environ.get('NCOL', '20000'))
cols = [(random.randrange(len(V0)), random.randrange(len(CCe))) for _ in range(NC)]
cv = np.array([c[0] for c in cols]); cc = np.array([c[1] for c in cols])
SC = 2**E*int(1/float(volKn*volphi1))                  # makes the sections integral
ItabI = np.rint(Itab*SC/(2**E)).astype(np.int64)       # Itab*volumes... integer counts
assert np.allclose(ItabI*(2**E)/SC, Itab)
A = np.zeros((nr, NC), dtype=np.int64)
for i, k in enumerate(reps):
    Mx = linmap(k); img = (V0[cv]@Mx) % (2**E); okb = img[:, 0] == 0; nui = img[:, 1]*(2**E)+img[:, 2]
    A[i, okb] = ItabI[cc[okb], nui[okb]]
# true section values = A/SC
print('built A', A.shape, 'time', round(time.time()-t0))
# greedy independent columns (float QR on random order)
order = np.random.RandomState(1).permutation(NC)
chosen = []; Q = np.zeros((nr, 0))
for j in order:
    v = A[:, j].astype(float)
    if not v.any(): continue
    w = v - Q@(Q.T@v)
    if np.linalg.norm(w) > 1e-8*np.linalg.norm(v):
        Q = np.hstack([Q, (w/np.linalg.norm(w))[:, None]]); chosen.append(j)
        if len(chosen) == nr: break
B = A[:, chosen]
print('independent columns', len(chosen), 'time', round(time.time()-t0))
mus = list(itertools.product(range(4), range(4)))
Tg = np.array([[(T.omega(k)@T.phi_vec(*st))[T.zero_i] for st in mus] for k in reps])
print('targets time', round(time.time()-t0))
def split(col):
    """col = a + b sqrt2 entrywise, a,b in (1/8)Z: return integer vectors 8a, 8b"""
    a = np.zeros(nr, dtype=np.int64); b = np.zeros(nr, dtype=np.int64)
    for i, x in enumerate(col):
        if abs(x*8-round(x*8)) < 1e-7: a[i] = round(x*8)
        else:
            y = x*8/np.sqrt(2); assert abs(y-round(y)) < 1e-7, x; b[i] = round(y)
    return a, b
Bf = B.astype(float)
maxk = 0; report = []
for j, st in enumerate(mus):
    comps = split(Tg[:, j].real)+split(Tg[:, j].imag)
    for ci, tv in enumerate(comps):
        if not tv.any(): continue
        # solve (B/SC) y = tv/8  =>  B y = tv*SC/8
        rhs = tv*SC/8.0
        y = np.linalg.solve(Bf, rhs)
        for k in range(0, 64):
            yk = y*2**k
            if np.max(np.abs(yk-np.rint(yk))) < 1e-6: break
        yi = [int(round(t)) for t in y*2**k]
        # exact verification with python ints
        lhs = [sum(int(B[i, c])*yi[c] for c in range(nr) if yi[c]) for i in range(nr)]
        exact = all(lhs[i]*8 == int(tv[i])*SC*2**k for i in range(nr))
        maxk = max(maxk, k); report.append((st, ci, k, exact))
for r_ in report: print(' mu', r_[0], ['re rat', 're sqrt2', 'im rat', 'im sqrt2'][r_[1]], 'denominator 2^%d' % r_[2], 'exact' if r_[3] else 'NOT EXACT')
print(T.PAIR, 'max denominator 2^%d over chosen basis; all exact:' % maxk, all(r_[3] for r_ in report), 'time', round(time.time()-t0))
