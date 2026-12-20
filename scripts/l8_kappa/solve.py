"""Rank of the targets, a spanning set of test sections, and the exact solution (denominators)."""
import pickle, random, time, sys
from tests import *
import flint
CONST = Fr(3, 16)       # (1-1/4)|D/D_E|_2^{1/2} L(1,chi_v)/vol(O), D = |D_tau D_u| = 2^10 m, D_E = 2^6 m^2-type, chi_v ramified
dat = pickle.load(open(f'/home/claude/work/l8_targets_m{M}.pkl', 'rb'))
tg = dat['targets']
p = 2**31-1
# target columns: (mu, j) -> rational vector over reps
TC = {}
for mu in range(64):
    for j in range(16):
        col = [CONST*sc*int(vals[mu][j]) for (sc, vals) in tg]
        if any(col): TC[(mu, j)] = col
print('nonzero target columns', len(TC), flush=True)
def modp(x): x = Fr(x); return (x.numerator % p)*pow(x.denominator % p, -1, p) % p
Tm = flint.nmod_mat([[modp(TC[key][i]) for key in TC] for i in range(len(REPS))], p)
rT = Tm.rank(); print('rank of targets mod p', rT, flush=True)
# random test columns
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
chosen = []; basis = None; rk = 0; tries = 0; T0 = time.time()
cols_int = []
while tries < int(sys.argv[2]) if len(sys.argv) > 2 else 60000:
    tries += 1
    v0 = (random.randrange(32), random.randrange(32), (random.randrange(32), random.randrange(32)))
    ci = random.randrange(1024)
    col = column(v0, ci)
    if not col.any(): continue
    cols_int.append(((v0, ci), col))
print('nonzero test columns', len(cols_int), 'of', tries, round(time.time()-T0), 's', flush=True)
Am = flint.nmod_mat([[int(c[1][i]) % p for c in cols_int] for i in range(len(REPS))], p)
rA = Am.rank(); print('rank of test sections mod p', rA, flush=True)
AT = flint.nmod_mat([[int(c[1][i]) % p for c in cols_int]+[modp(TC[key][i]) for key in TC] for i in range(len(REPS))], p)
print('rank of [tests | targets] mod p', AT.rank(), flush=True)
pickle.dump({'cols': cols_int}, open(f'/home/claude/work/l8_tests_m{M}.pkl', 'wb'))
