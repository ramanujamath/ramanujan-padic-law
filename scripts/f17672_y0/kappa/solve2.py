"""Solve the matching equation at 2: target = sum_j a_j F_{phi_j} on the 144 coset pairs, for every
2-part mu, every rational coordinate (basis zeta_16^r, r < 8) of the target, both orientations and both psi.
Reports the denominators of the solutions and checks integrality through the Hermite normal form."""
import sys, random, flint, time
from targets2 import *
from rank2 import sample, Fsec_fast, pairs
SEED = int(os.environ.get('SEED', '1')); NT = int(os.environ.get('NT', '400')); BB = int(os.environ.get('BB', '4'))
rng = random.Random(SEED)
cols = []; labs = []
while len(cols) < NT:
    X0, c = sample(rng, BB)
    col = [Fsec_fast(X0, c, BB, k1, k2) for (k1, k2) in PAIRS]
    if any(col): cols.append(col); labs.append((X0, c))
den = 1
for col in cols:
    for x in col: den = den*x.denominator//__import__('math').gcd(den, x.denominator)
Mz = flint.fmpz_mat([[int(x*den) for x in col] for col in cols]).transpose()     # 144 x NT, integral
print('NT', NT, 'common denominator of test sections', den, 'rank', Mz.rank())
# lattice spanned by the integral combinations: HNF of the column space
H = Mz.transpose().hnf()                       # rows span the same Z-module
Hrows = [[H[i, j] for j in range(H.ncols())] for i in range(H.nrows()) if any(H[i, j] != 0 for j in range(H.ncols()))]
Hm = flint.fmpz_mat(Hrows)
print('lattice rank', Hm.nrows(), ' |det| =', abs(flint.fmpq_mat(Hm).det()) if Hm.nrows() == Hm.ncols() else None)
Hinv = flint.fmpq_mat(Hm).inv() if Hm.nrows() == Hm.ncols() else None
CONST = Fr(os.environ.get('CONST', '1'))
worst = 1
for mu in MUS:
    t = target(mu)
    dens = []
    for r in range(NC):
        vec = [t[i].c[r]*CONST for i in range(len(PAIRS))]
        if all(v == 0 for v in vec): dens.append(1); continue
        # coordinates of den*vec in the lattice basis: x H = den*vec
        v = flint.fmpq_mat([[flint.fmpq((x*den).numerator, (x*den).denominator) for x in vec]])
        x = v*Hinv
        d = 1
        for j in range(x.ncols()):
            q = x[0, j]; d = d*int(q.q)//__import__('math').gcd(d, int(q.q))
        dens.append(d)
    w = max(dens); worst = max(worst, w)
    print('mu', mu, ' denominators over the integral span (per zeta-coordinate):', dens)
print('ORIENT', ORIENT, 'PSI', PSI, 'CONST', CONST, ': worst denominator', worst)
assert worst == 1 or CONST.denominator % 2 == 1
