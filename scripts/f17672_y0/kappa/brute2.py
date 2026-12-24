"""Independent brute-force evaluation of the local integral (3.38) at the split prime 2, by counting grid points:
x, lam_1, lam_2 run over 2^-G Z / 2^H Z, t = 2^n u over n in [-R, R] and odd u mod 2^U.  Checks
(a) Lemma 3.2 of BLY for the maximal lattice and trivial character: F(1) = (1-1/4) L(1,1)^2 = 3 (truncated sum);
(b) agreement with tests2.Fsec_fast on random test functions and random k (the reading used in solve2.py)."""
from fractions import Fraction as Fr
import random, itertools
from tests2 import Fsec_fast, v2i, A_
def chi_t(n, u, trivial=False):
    if trivial: return 1
    return (1 if u % 8 in (1, 7) else -1)*(-1)**(n % 2)
def F_brute(phi0, phi1, k1, k2, G=1, H=4, R=4, U=6, trivial=False):
    a, b, c, d = k1; e, f, g, h = k2
    # k^{-1} X = k1^{-1} X k2^{-t};  k1^{-1} = (d -b; -c a)
    i1 = (d, -b, -c, a); i2 = (h, -f, -g, e)
    grid = [Fr(j, 2**G) for j in range(2**(G+H))]
    tot = Fr(0)
    for n in range(-R, R+1):
        for u in range(1, 2**U, 2):
            t = Fr(2)**n*u; s = Fr(0)
            for x in grid:
                for l1 in grid:
                    for l2 in grid:
                        X = [[x, l1], [l2, Fr(0)]]
                        K1 = [[i1[0], i1[1]], [i1[2], i1[3]]]; K2t = [[i2[0], i2[2]], [i2[1], i2[3]]]
                        Y = [[sum(K1[p][q]*X[q][r]*K2t[r][j] for q in range(2) for r in range(2)) for j in range(2)] for p in range(2)]
                        if phi0(Y) and phi1((l1/t, t*l2)): s += 1
            tot += chi_t(n, u, trivial)*s*Fr(1, 2**((G+0)*0))/2**(U-1)
    # cell volume: dx dl1 dl2 cells of volume 2^-H each
    return tot/Fr(2**(3*H))
def vq(q):
    q = Fr(q)
    return 10**9 if q == 0 else v2i(abs(q.numerator))-v2i(q.denominator)
I = (1, 0, 0, 1)
# (a) maximal lattice, trivial character, |n| <= R: expected sum_{|n|<=R} 2^-|n| -> 3
maxl0 = lambda Y: all(vq(Y[i][j]) >= 0 for i in range(2) for j in range(2))
maxl1 = lambda m: vq(m[0]) >= 0 and vq(m[1]) >= 0
R = 3
val = F_brute(maxl0, maxl1, I, I, G=0, H=4, R=R, U=3, trivial=True)
print('(a) maximal lattice, trivial rho, |n|<=%d: F(1) =' % R, val, ' expected', sum(Fr(1, 2**abs(n)) for n in range(-R, R+1)), '(-> 3 = (1-1/4) L(1,1)^2)')
# (b) random test functions: vectorized grid count (x, lam_1, lam_2 integers mod 2^H; the X0-condition forces
# integrality for k in SL_2(Z_2)), t = 2^n u with |n| <= R, u odd mod 2^U
import numpy as np
def F_grid(X0, c, B_, k1, k2, H=6, R=2, U=7):
    a, b, cc, d = k1; e, f, g, h = k2
    i1 = (d, -b, -cc, a); i2 = (h, -f, -g, e)
    r = np.arange(2**H, dtype=np.int64)
    x, l1, l2 = np.meshgrid(r, r, r, indexing='ij')
    # Y = i1 X i2^t, X = (x l1; l2 0)
    t11 = i1[0]*x+i1[1]*l2; t12 = i1[0]*l1; t21 = i1[2]*x+i1[3]*l2; t22 = i1[2]*l1
    Y = [[t11*i2[0]+t12*i2[1], t11*i2[2]+t12*i2[3]], [t21*i2[0]+t22*i2[1], t21*i2[2]+t22*i2[3]]]
    ok0 = np.ones(x.shape, dtype=bool)
    for i in range(2):
        for j in range(2): ok0 &= ((Y[i][j]-X0[2*i+j]) % 2**A_ == 0)
    tot = Fr(0)
    for n in range(-R, R+1):
        for u in range(1, 2**U, 2):
            if n >= 0:
                o1 = ((l1 - (2**n)*u*c[0]) % 2**(B_+n) == 0); o2 = (((2**n)*u*l2 - c[1]) % 2**B_ == 0)
            else:
                o1 = (((2**(-n))*l1 - u*c[0]) % 2**B_ == 0); o2 = ((u*l2 - (2**(-n))*c[1]) % 2**(B_-n) == 0)
            cnt = int((ok0 & o1 & o2).sum())
            if cnt: tot += chi_t(n, u)*Fr(cnt, 2**(U-1))
    return tot/Fr(2**(3*H))
rng = random.Random(5); bad = 0
for trial in range(12):
    B_ = 4
    while True:
        c = tuple(rng.choice([x for x in range(1, 16) if v2i(x) < 2]) for _ in range(2))
        X0 = tuple(rng.randrange(8) for _ in range(4))
        if (X0[0]*X0[3]-X0[1]*X0[2]+c[0]*c[1]) % 8 == 0: break
    RP = [(1, 0, cc_, 1) for cc_ in range(8)] + [(0, -1, 1, dd) for dd in range(0, 8, 2)]
    nz = [(p, q) for p in RP for q in RP if Fsec_fast(X0, c, B_, p, q) != 0]
    k1, k2 = rng.choice(nz) if (nz and trial % 3) else (rng.choice(RP), rng.choice(RP))
    vb = F_grid(X0, c, B_, k1, k2)
    vf = Fsec_fast(X0, c, B_, k1, k2)
    print('(b)', X0, c, k1, k2, ' grid count', vb, ' formula', vf)
    bad += (vb != vf)
print('(b) mismatches:', bad)
