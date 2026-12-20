"""Test sections F_{phi_{v0,c},rho}(k) at the 1280 coset representatives (integer arithmetic mod 2^e in O),
phi_{v0,c} = Char(v0 + 2^e V0) (x) Char(c + 2^{e+1} O), V0 = Z_2^2 x O (d^{-1} = O at 2), e = 5.
Formula as in scripts/kappa_p2/p2base.py:
  F(k) = 2^{-e} [b(k v0) = 0 mod 2^e] vol(K_{e+1}) vol(2^{e+1}O) sum_{h in F^1/K_{e+1}} rho(h) [h c = nu(k v0) mod 2^e]."""
from base import *
import numpy as np
E_L = 5; NN = E_L+1; MOD = 2**E_L
q = (M-1)//4                         # w^2 = w + q, conj(w) = 1 - w
def mul(a, b, mod=MOD):
    return ((a[0]*b[0]+q*a[1]*b[1]) % mod, (a[0]*b[1]+a[1]*b[0]+a[1]*b[1]) % mod)
def conjI(a, mod=MOD): return ((a[0]+a[1]) % mod, (-a[1]) % mod)
def add(a, b, mod=MOD): return ((a[0]+b[0]) % mod, (a[1]+b[1]) % mod)
def fromK(z, mod=MOD): c0, c1 = coords(z); return (res(c0, mod), res(c1, mod))
def idxI(a, mod=MOD): return a[0]*mod+a[1]
img = F1_classes(NN)
H = [(fromK(h, 2**NN), r) for h, r in img.values()]
nH = len(H)
# I[c, nu] (integer part): sum rho(h) [h c = nu mod 2^e], c over O/2^e (representatives), nu over O/2^e
Itab = np.zeros((MOD*MOD, MOD*MOD), dtype=np.int64)
for c0 in range(MOD):
    for c1 in range(MOD):
        c = (c0, c1); ci = idxI(c)
        for h, r in H:
            hc = mul((h[0] % MOD, h[1] % MOD), c)
            Itab[ci, idxI(hc)] += r
scale = Fr(1, 2**E_L)*Fr(1, nH)*Fr(1, 4**NN)
def reps_int():
    Oe = [(i, j) for i in range(MOD) for j in range(MOD)]
    isu = lambda a: ((a[0]*a[0]+a[0]*a[1]-q*a[1]*a[1]) % 2) == 1
    def inv(a):
        for b in Oe:
            if mul(a, b) == (1, 0): return b
    invt = {a: inv(a) for a in Oe if isu(a)}
    R = []
    for d in Oe:                      # (1, d): c unit -> k = (0, -1; 1, d)
        R.append(((0, 0), ((-1) % MOD, 0), (1, 0), d))
    for c in Oe:                      # (c, 1), c in 2O: k = (1, 0; c, 1)
        if not isu(c): R.append(((1, 0), (0, 0), c, (1, 0)))
    return R
REPS = reps_int()
def act(k, v0):
    A_, B_, C_, D_ = k; a, b, nu = v0
    # R = k Lam conj(k)^T, Lam = [[a, nu],[nu', b]]
    nuc = conjI(nu)
    L00 = add(mul(A_, (a, 0)), mul(B_, nuc)); L01 = add(mul(A_, nu), mul(B_, (b, 0)))
    L10 = add(mul(C_, (a, 0)), mul(D_, nuc)); L11 = add(mul(C_, nu), mul(D_, (b, 0)))
    # times conj(k)^T = [[A', C'],[B', D']]
    R01 = add(mul(L00, conjI(C_)), mul(L01, conjI(D_)))
    R11 = add(mul(L10, conjI(C_)), mul(L11, conjI(D_)))
    return R11, R01
def column(v0, ci):
    col = np.zeros(len(REPS), dtype=np.int64)
    for i, k in enumerate(REPS):
        R11, R01 = act(k, v0)
        assert R11[1] == 0
        if R11[0] == 0: col[i] = Itab[ci, idxI(R01)]
    return col
