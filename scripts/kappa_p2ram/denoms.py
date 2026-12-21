"""Explicit matching sections at p=2: choose 384 independent test sections, solve exactly for each target component,
and report the 2-power denominators (prop:L8kappa2)."""
import sympy as sp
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
PH = np.array([T.phi_vec(*st) for st in mus]).T
Tg = np.array([(T.omega(k)@PH)[T.zero_i] for k in reps])
print('targets time', round(time.time()-t0))
def split(col):
    """col = a + b sqrt2 entrywise, a,b in (1/8)Z: return integer vectors 8a, 8b"""
    a = np.zeros(nr, dtype=np.int64); b = np.zeros(nr, dtype=np.int64)
    for i, x in enumerate(col):
        if abs(x*8-round(x*8)) < 1e-7: a[i] = round(x*8)
        else:
            y = x*8/np.sqrt(2); assert abs(y-round(y)) < 1e-7, x; b[i] = round(y)
    return a, b
from sympy.polys.matrices import DomainMatrix
from sympy import ZZ, QQ
import math as _m
comps_all = []; labels = []
for j, st in enumerate(mus):
    comps = split(Tg[:, j].real)+split(Tg[:, j].imag)
    for ci, tv in enumerate(comps):
        if tv.any(): comps_all.append(tv); labels.append((st, ci))
# exact solve  (B/SC) y = tv/8  <=>  B y = tv*SC/8 ; all RHS at once over QQ
RHS = np.array(comps_all, dtype=object).T*(SC//8) if SC % 8 == 0 else None
Mrows = [[ZZ(int(B[i, c])) for c in range(nr)]+[ZZ(int(RHS[i, k])) for k in range(RHS.shape[1])] for i in range(nr)]
Dm = DomainMatrix(Mrows, (nr, nr+RHS.shape[1]), ZZ).convert_to(QQ)
R, piv = Dm.rref()
assert list(piv[:nr]) == list(range(nr)), 'B singular'
Rl = R.to_Matrix()
maxden = 1; report = []
for k, lab in enumerate(labels):
    y = [Rl[i, nr+k] for i in range(nr)]
    den = 1
    for t in y: den = den*t.q//_m.gcd(den, t.q)
    # exact check
    yi = [int(t*den) for t in y]
    lhs = B.astype(object)@np.array(yi, dtype=object)
    exact = all(int(lhs[i]) == int(RHS[i, k])*den for i in range(nr))
    f = sp.factorint(den) if den > 1 else {}
    report.append((lab, f, exact)); maxden = maxden*den//_m.gcd(maxden, den)
import sympy as sp
for lab, f, ex in report: print(' mu', lab[0], ['re rat', 're sqrt2', 'im rat', 'im sqrt2'][lab[1]], 'coefficient denominator', f, 'exact' if ex else 'NOT EXACT')
print(T.PAIR, 'lcm of coefficient denominators', sp.factorint(maxden), 'all exact:', all(r_[2] for r_ in report), 'time', round(time.time()-t0))
