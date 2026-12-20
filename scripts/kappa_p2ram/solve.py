"""Local matching at p=2 for the log 2 value: equivariance checks of the test sections, then the targets in their span."""
import os, sys, time, random, itertools, numpy as np
os.environ.setdefault('ELEV', '4')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tests import *
import targets as T
t0 = time.time()
random.seed(int(os.environ.get('SEED', '7')))
NC = int(os.environ.get('NCOL', '6000'))
cols = [(random.randrange(len(V0)), random.randrange(len(CCe))) for _ in range(NC)]
cv = np.array([c[0] for c in cols]); cc = np.array([c[1] for c in cols])
def F_sub(g):
    Mx = linmap(g)
    img = (V0[cv]@Mx) % (2**E)
    okb = img[:, 0] == 0
    nui = img[:, 1]*(2**E)+img[:, 2]
    out = np.zeros(NC)
    out[okb] = Itab[cc[okb], nui[okb]]
    return out/(2**E)
gm = T.gmul
reps = coset_reps()
print('reps', len(reps), 'time', round(time.time()-t0))
# equivariance checks on a few reps
Oe = elems_mod(E); Ue = [u for u in Oe if isunit(u)]
bad = tot = 0
for k in random.sample(reps, 12):
    base_ = F_sub(k)
    for a in random.sample(Ue, 3):
        tot += 1; bad += not np.allclose(F_sub(gm((a, K(0), K(0), a.inv()), k)), chi(a)*base_)
    for b in random.sample(Oe, 3):
        tot += 1; bad += not np.allclose(F_sub(gm((K(1), b, K(0), K(1)), k)), base_)
    for b in random.sample(elems_mod(1), 2):
        for kp in [(K(1), (2**E)*b, K(0), K(1)), (K(1), K(0), (2**E)*b, K(1))]:
            tot += 1; bad += not np.allclose(F_sub(gm(k, kp)), base_)
print('test sections: equivariance checks', tot, 'failures', bad)
A = np.array([F_sub(k) for k in reps])           # rows: reps, cols: test functions
rk = np.linalg.matrix_rank(A)
print('rank of', A.shape, '=', rk, 'time', round(time.time()-t0))
# targets
mus = list(itertools.product(range(4), range(4)))
phis = {st: T.phi_vec(*st) for st in mus}
Om = {}
def omega_cached(k):
    key = tuple((x.x, x.y) for x in k)
    if key not in Om: Om[key] = T.omega(k)
    return Om[key]
Tg = np.array([[(omega_cached(k)@phis[st])[T.zero_i] for st in mus] for k in reps])    # reps x 16
print('targets computed, time', round(time.time()-t0))
# span test: rank of [A | Tg]
for j, st in enumerate(mus):
    aug = np.linalg.matrix_rank(np.hstack([A, Tg[:, [j]].real, Tg[:, [j]].imag]))
    print(' mu', st, 'rank with target (re, im):', aug, 'target zero?', np.allclose(Tg[:, j], 0))
np.save(f'/tmp/p2_{T.PAIR}_A.npy', A); np.save(f'/tmp/p2_{T.PAIR}_T.npy', Tg)
np.save(f'/tmp/p2_{T.PAIR}_cols.npy', np.array(cols))
