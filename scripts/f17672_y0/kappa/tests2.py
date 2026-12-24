"""Test sections at the split prime 2: for phi = Char(X0 + 2^A M_2(Z_2)) (x) Char(c + 2^B O_{F_2}),
V_0 = M_2(Q_2) (X = (a nu1; nu2 b), det X = ab - nu nu'), g = (g1,g2) in SL_2(Q_2)^2 acting by X -> g1 X g2^t,
H_1(Q_2) = {(t,1/t)}, rho_2(t) = chi_v(t) = (t,-6)_2 (conductor 8, chi_v(2) = -1),
F_phi(k) = int_{Q_2^x} rho(t) int phi(k^-1 (x,0,lam), h_t^-1 lam) dx dlam d^x t   (BLY (3.38)),
self-dual measures (vol Z_2 = 1 on each coordinate of F_2 = Q_2^2), vol Z_2^x = 1."""
from fractions import Fraction as Fr
import itertools
def v2i(n):
    if n == 0: return 10**9
    v = 0
    while n % 2 == 0: n //= 2; v += 1
    return v
def chi_t(n, u):
    """rho_2(2^n u) for an odd integer u."""
    s = 1 if u % 8 in (1, 7) else -1
    return s*(-1)**(n % 2)
def ballint(x, k, y, l):
    """vol((x + 2^k Z_2) cap (y + 2^l Z_2)) for 2-adic integers/rationals x, y given as Fractions."""
    m = min(k, l); d = Fr(x) - Fr(y)
    if d != 0:
        n_, dd = d.numerator, d.denominator
        vd = v2i(abs(n_)) - v2i(dd)
        if vd < m: return Fr(0)
    return Fr(1, 2**max(k, l))
A_ = 3
def Fsec(X0, c, B_, k1, k2, NU=None):
    """F_phi(k1,k2); X0 = (x11,x12,x21,x22) integers mod 2^A, c = (c1,c2) integers mod 2^B with 0 <= v(c_j) < B."""
    a, b, cc, d = k1; e_, f, g, h = k2
    X = [[X0[0], X0[1]], [X0[2], X0[3]]]
    K1 = [[a, b], [cc, d]]; K2t = [[e_, g], [f, h]]
    Y = [[sum(K1[i][p]*X[p][q]*K2t[q][j] for p in range(2) for q in range(2)) for j in range(2)] for i in range(2)]
    if Fr(Y[1][1]).numerator % 2**A_ != 0 and v2i(Fr(Y[1][1]).numerator) - v2i(Fr(Y[1][1]).denominator) < A_: return Fr(0)
    c1, c2 = c; vc1, vc2 = v2i(c1), v2i(c2)
    assert vc1 < B_ and vc2 < B_
    NU = NU or (B_ + A_ + 4)
    tot = Fr(0)
    for n in range(-vc1, vc2+1):
        s = Fr(0)
        for u in range(1, 2**NU, 2):
            t = Fr(2)**n*u
            v1 = ballint(Y[0][1], A_, t*c1, B_+n)
            if v1 == 0: continue
            v2_ = ballint(Y[1][0], A_, Fr(c2)/t, B_-n)
            if v2_ == 0: continue
            s += chi_t(n, u)*v1*v2_
        tot += s/2**(NU-1)
    return Fr(1, 2**A_)*tot

import numpy as np
_UCACHE = {}
def _ulist(NU):
    if NU not in _UCACHE:
        u = np.arange(1, 2**NU, 2, dtype=np.int64)
        uinv = np.array([pow(int(x), -1, 2**NU) for x in u], dtype=np.int64)
        chi = np.where((u % 8 == 1) | (u % 8 == 7), 1, -1).astype(np.int64)
        _UCACHE[NU] = (u, uinv, chi)
    return _UCACHE[NU]
def Fsec_fast(X0, c, B_, k1, k2, NU=None):
    """same as Fsec for integral k1, k2 (exact; the u-sum is a sum over odd u mod 2^NU)."""
    a, b, cc, d = [int(x) for x in k1]; e_, f, g, h = [int(x) for x in k2]
    x11, x12, x21, x22 = X0
    # Y = K1 X K2^t
    t11 = a*x11+b*x21; t12 = a*x12+b*x22; t21 = cc*x11+d*x21; t22 = cc*x12+d*x22
    Y12 = t11*g+t12*h; Y21 = t21*e_+t22*f; Y22 = t21*g+t22*h
    if Y22 % 2**A_: return Fr(0)
    c1, c2 = c; vc1, vc2 = v2i(c1), v2i(c2)
    NU = NU or (A_ + B_ + 3)
    u, uinv, chi = _ulist(NU)
    tot = Fr(0)
    for n in range(-vc1, vc2+1):
        # component 1: Y12 = 2^n u c1 mod 2^min(A, B+n), weight 2^-max(A, B+n)
        m1 = min(A_, B_+n); w1 = max(A_, B_+n)
        tc1 = (u*(c1 >> -n) if n < 0 else (u*c1) << n)
        ok1 = ((Y12 - tc1) % 2**m1 == 0)
        m2 = min(A_, B_-n); w2 = max(A_, B_-n)
        c2t = (uinv*(c2 >> n) if n >= 0 else (uinv*c2) << (-n))
        ok2 = ((Y21 - c2t) % 2**m2 == 0)
        s = int(chi[ok1 & ok2].sum())
        if s: tot += Fr(s*(-1)**(n % 2), 2**(w1+w2+NU-1))
    return Fr(1, 2**A_)*tot
