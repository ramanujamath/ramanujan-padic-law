"""Test sections F_{phi_{v0,c}, rho_2} at level 2^E (reading of [BLY,(3.38)] as in prop:kappa2, with the ramified rho_2)."""
import os, itertools, numpy as np
from base import *
E = int(os.environ.get('ELEV', '4')); NN = E+1
idxD = 4                                   # [d^{-1}:O] at 2 for Q(sqrt3)
def F1_image(n):
    img = {}
    us = [u for u in elems_mod(n+2) if isunit(u)]
    for pref in (K(1), K(-2, -1)):
        for u in us:
            h = pref*u*u.conj().inv()
            k = cls(h, Ob, n); v = rho(h)
            if k in img: assert img[k][1] == v
            else: img[k] = [h, v]
    return img
F1img = F1_image(NN)
volKn = Fr(1, len(F1img)); volphi1 = Fr(idxD, 4**NN)
NUc = [(i, j) for i in range(2**E) for j in range(2**E)]          # nu classes in Db mod 2^E
CCe = [fromcls(t, Db) for t in NUc]                                 # c classes
# Itab[ci][nu-class index]
H = [(h, v) for (h, v) in F1img.values()]
nuindex = {t: i for i, t in enumerate(NUc)}
Itab = np.zeros((len(CCe), len(NUc)))
for ci, c in enumerate(CCe):
    for h, v in H:
        Itab[ci, nuindex[cls(h*c, Db, E)]] += v
Itab *= float(volKn*volphi1)
def act0(g, v):
    A_, B_, C_, D_ = g; a, b, nu = v
    L = [[K(a), nu], [nu.conj(), K(b)]]
    G = [[A_, B_], [C_, D_]]; Gc = [[A_.conj(), C_.conj()], [B_.conj(), D_.conj()]]
    def mul(X, Y): return [[X[i][0]*Y[0][j]+X[i][1]*Y[1][j] for j in range(2)] for i in range(2)]
    R = mul(mul(G, L), Gc)
    return (R[0][0].x, R[1][1].x, R[0][1])
def linmap(g):
    """images of the Z_2-basis (a,b,nu=Db0,nu=Db1) under v -> (b(gv) mod 2^E, nu(gv) class mod 2^E d^{-1})"""
    basis = [(1, 0, K(0)), (0, 1, K(0)), (0, 0, Db[0]), (0, 0, Db[1])]
    out = []
    for v in basis:
        a, b, nu = act0(g, v)
        out.append((res(b, 2**E),) + cls(nu, Db, E))
    return np.array(out, dtype=np.int64)           # 4 x 3
# all v0 as integer coordinate vectors (a,b,n0,n1) mod 2^E
V0 = np.array(list(itertools.product(range(2**E), repeat=4)), dtype=np.int64)
def column_block(g):
    """returns array (len(V0), len(CCe)) of F(v0,c,g)"""
    Mx = linmap(g)
    img = (V0@Mx) % (2**E)                        # columns: b, nu0, nu1
    okb = (img[:, 0] == 0)
    nui = img[:, 1]*(2**E)+img[:, 2]
    blk = np.zeros((len(V0), len(CCe)))
    blk[okb, :] = Itab[:, nui[okb]].T
    return blk/(2**E)
def coset_reps():
    Oe = elems_mod(E); unitsE = [u for u in Oe if isunit(u)]
    reps = []; seen = set()
    for c in Oe:
        for d in Oe:
            if not (isunit(c) or isunit(d)): continue
            key = min(tuple(cls(u*c, Ob, E)+cls(u*d, Ob, E)) for u in unitsE)
            if key in seen: continue
            seen.add(key)
            reps.append((d.inv(), K(0), c, d) if isunit(d) else (K(0), -c.inv(), c, d))
    return reps
