"""Targets (omega(k) Char(L+mu))(0) at the coset representatives k of B(O)\\SL_2(O)/K(32), exactly,
for all 64 classes mu in L'/L, as vectors over Q in the basis zeta_32^j, j < 16."""
from weil import *
import pickle, sys, time
E_L = 5
Oe = elems_mod(E_L)
def ckey(z): return cls(z, E_L)
# P^1(O/32): (1, d) for all d, and (c, 1) for c in 2O
reps = [(K(1), d) for d in Oe]+[(c, K(1)) for c in Oe if not isunit(c)]
# phi_mu as 0/1 matrices on D1 x D2
def inLmu(z, s, t):
    mu = [Fr(0), Fr(s, 8), Fr(t), Fr(0)]
    return inL(BmLinv, [z[i]-mu[i] for i in range(4)])
def zvec(t1, t2):
    a = Oact_vec(t1, e1); b = Oact_vec(t2, e2); return [a[i]+b[i] for i in range(4)]
# class of z in L'/L (or None): compute L-coordinates once
PHI = {}
cl = np.full((NF[0], NF[1]), -1, dtype=np.int64)
for i1, t1 in enumerate(ELS[0]):
    for i2, t2 in enumerate(ELS[1]):
        z = zvec(t1, t2)
        cc = [z[0], z[1], z[2]/8, z[3]]  # coordinates in the basis of L = diag(1,1,8,1)
        # z in L' iff y in (1/8)Z, others integral; class (8y mod 8, u/8... )
        x, y, u, v = cc
        if v2(x) >= 0 and v2(v) >= 0 and v2(u*8) >= 0 and v2(y*8) >= 0:
            # mu = (0, s/8; t, 0) with s = 8y mod 8, t = (8u) mod 8 (u is the coefficient of 8c)
            s = res(y*8, 8); t = res(u*8, 8)
            cl[i1, i2] = s*8+t
def red(v): return reduce_cyclo(v)
def conv(a, b):   # group ring product in Z[C_P]
    out = np.zeros(P, dtype=object)
    for j in np.nonzero(a)[0]:
        out += int(a[j])*np.roll(b.astype(object), j)
    return out
def rowvec_d_unit(i, x):   # delta0 . w^{-1} n(-x) w  (unnormalized, scale 1/n^2... here n^{-1} per w)
    n = NF[i]; r = np.zeros((n, P), dtype=np.int64); r[0, 0] = 1
    r = r_w(i, r, inverse=True)
    r = r_roll(r, nphase(i, -x))
    r = r_w(i, r)
    return r            # true row = r / n  (two factors 1/sqrt n)
def rowvec_c_unit(i, a, y):  # delta0 . w m(a) n(y), a = -c, y = d/c; true row = r / sqrt n
    n = NF[i]; r = np.zeros((n, P), dtype=np.int64); r[:, 0] = 1
    r = r_m(i, r, a)
    r = r_roll(r, nphase(i, y))
    return r
MASKS = np.array([(cl == mu).astype(np.int64) for mu in range(64)])   # (64, n1, n2)
IDX = (np.arange(P)[None, :]-np.arange(P)[:, None]) % P                # IDX[i,k] = k-i
def values(r1, r2):
    U = MASKS @ r2                                   # (64, n1, P)
    C = np.einsum('ti,mtj->mij', r1, U)              # (64, P, P): sum_t r1[t,i] U[m,t,j]
    tot = np.zeros((64, P), dtype=np.int64)
    for i in range(P):
        tot += C[:, i, IDX[i]]                       # tot[m,k] += C[m,i,k-i]
    return tot[:, :P//2]-tot[:, P//2:]
if __name__ == '__main__':
    T0 = time.time()
    MUS = list(range(64))
    out = []          # list over reps of (scale, {mu: 16-vector of ints})
    for ri, (c, d) in enumerate(reps):
        if isunit(d):
            x = c*d.inv()
            r1 = rowvec_d_unit(0, x); r2 = rowvec_d_unit(1, x); scale = Fr(1, NF[0]*NF[1])
        else:
            a = -c; y = d*c.inv()
            r1 = rowvec_c_unit(0, a, y); r2 = rowvec_c_unit(1, a, y); scale = Fr(1, 2**(k1+k2))
        V = values(r1, r2); vals = {mu: V[mu] for mu in MUS}
        out.append((scale, vals))
        if ri % 100 == 0: print(ri, len(reps), round(time.time()-T0), flush=True)
    pickle.dump({'reps': [(ckey(c), ckey(d)) for c, d in reps], 'targets': out, 'k': (k1, k2)},
                open(f'/home/claude/work/l8_targets_m{M}.pkl', 'wb'))
    print('done', len(reps), 'reps', round(time.time()-T0), 's')
