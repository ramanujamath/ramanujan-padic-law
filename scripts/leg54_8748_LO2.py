"""Leg54 at 1/8748, round 2: the p^2 digit of LO = S_lo - (80/81)^h T_lo through the V-form (lem:leg8748LOv).

Notation of scripts/leg54_8748_LO.py; t = 80/81, kappa0 = C(2p-1,p-1)/4^(p-1), beta_k = (1/3)_k(2/3)_k/k!^2,
c_k = (-1)^k C(p-1,k),
  v_j = 81^(j+1-p) 2^j t^j j! C(p-1,j)/(2j+1)!!,  V_k = sum_{j<k} v_j,  D_V = sum_{k<=h} (1+9k) g_k w0^k V_k,
  Z_0 = sum_{m<p} C(p-1,m)(-t)^m/(2m+1),  Z_0* = Z_0 minus its term m = h,  Sigma = sum_{k<=h} beta_k c_k.
Checks:
  (1) exact V-form  S_lo = p kappa0 [Z_0 T_lo - 18 D_V - 81^(1-p) Sigma]   (Fractions, p = 7, 11, 13, 17; mod p^4 for all p);
  (2) K := Z_0* mod p satisfies (5/p) K == (-36 q2 + 36 q3 - 9 q5 + b5)/18 (mod p)          [proved: lem:leg8748K];
  (3) Sigma == chi (1 + p((2/3) q2 + 3 q3)) (mod p^2)                                     [proved: lem:leg8748Sigma];
      and Gamma' = sum_{m<j<=h} (1/j) prod_{i<=m} (j-i)/(j+i) == 2 q2 (mod p), m = floor(p/3), with the identities
      sum_i (-1)^i C(n,i)C(n+i,i) H_i = 2(-1)^n H_n,  sum_i (-1)^i C(n,i)C(n+i,i) O_i = 2(-1)^n sum_{odd l<=n} 1/l (exact, n < 30);
  (4) (delta)  D_V == chi p (20 q2 + 27 q3 + 5 q5 + 15 b5)/270 (mod p^2)                    [fitted, open];
  (5) with (2)-(4):  LO == -chi p + chi p^2 (-36 q2 + 176/5 q3 - 28/3 q5) (mod p^3), the p^2 digit of obs:leg8748LO.
b5 = the coefficient of sqrt5 in ((2+sqrt5)^(p^2-1) - 1)/p mod p (scripts/fit_p2.py: beta(5, p)).
Usage: python3 scripts/leg54_8748_LO2.py [PMAX]   (default 400; primes 7 <= p < PMAX)
"""
import sys, os
from fractions import Fraction as Fr
from math import comb, factorial
from sympy import primerange, kronecker_symbol as kr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from leg54_8748_halves import md, halves
from fit_p2 import beta as b5f


def fq(l, p, M): return (pow(l, p - 1, p * M) - 1) // p % M


def vform(p, P):
    """Return dict with S_lo (mod p^4 via the V-form), D_V, Sigma, T_lo (mod P), K = Z_0* mod p."""
    h = (p - 1) // 2
    inv = lambda a: pow(a, -1, P)
    t = md(Fr(80, 81), P); w0 = md(Fr(-1, 8640), P)
    g = [1]; be = [1]
    for k in range(h):
        g.append(g[-1] * (2*k+2) * (2*k+1) * (3*k+3) * (3*k+2) * (3*k+1) % P * inv((k+1) ** 5) % P)
        be.append(be[-1] * (3*k+1) * (3*k+2) % P * inv(9 * (k+1) ** 2) % P)
    c = [1]
    for j in range(1, p): c.append(c[-1] * (j - p) * inv(j) % P)        # (-1)^j C(p-1,j)
    i81p = pow(md(Fr(1, 81), P), p - 1, P)                                # 81^(1-p)
    v = []; df = 1; fj = 1
    for j in range(h):
        df = df * (2*j+1) % P
        if j: fj = fj * j % P
        v.append(81 ** (j+1) % P * i81p % P * md(Fr(1, 81), P) % P * pow(2*t, j, P) * fj % P * c[j] * (-1) ** j % P * inv(df) % P)
    V = DV = Tlo = Sg = 0
    for k in range(h + 1):
        wk = pow(w0, k, P)
        DV = (DV + (1 + 9*k) * g[k] * wk * V) % P
        Tlo = (Tlo + (18 + 162*k) * g[k] * wk) % P
        Sg = (Sg + be[k] * c[k]) % P
        if k < h: V = (V + v[k]) % P
    pZ0 = 0
    for mm in range(p):
        term = c[mm] * (-1) ** mm * pow(-t, mm, P) % P
        pZ0 = (pZ0 + (term if mm == h else p * term * inv(2*mm + 1))) % P
    k0 = 1
    for i in range(1, p): k0 = k0 * (p + i) * inv(i) % P
    k0 = k0 * pow(inv(4), p - 1, P) % P
    Slo = k0 * (pZ0 * Tlo - 18 * p * DV - i81p * p * Sg) % P
    K = sum(pow(t % p, mm, p) * pow(2*mm + 1, -1, p) for mm in range(p) if mm != h) % p
    return dict(Slo=Slo, DV=DV, Sg=Sg, Tlo=Tlo, K=K)


def exact_vform(p):
    h = (p - 1) // 2; z = Fr(1, 8748); t = Fr(80, 81); w0 = Fr(-1, 8640)
    g = [comb(2*k, k) ** 2 * comb(3*k, k) for k in range(p)]
    def poch(a, k):
        r = Fr(1)
        for i in range(k): r *= a + i
        return r
    def bino(a, m):
        r = Fr(1)
        for i in range(m): r = r * (a - i) / (i + 1)
        return r
    def dfact(n):
        r = 1
        while n > 1: r *= n; n -= 2
        return r
    beta = [poch(Fr(1, 3), k) * poch(Fr(2, 3), k) / factorial(k) ** 2 for k in range(p)]
    Slo = sum((-1) ** k * g[k] * sum((17 + 160*n) * 108 ** (n-k) * bino(Fr(2*n-1, 2), n-k) * z ** n for n in range(k, p)) for k in range(h + 1))
    Tlo = sum((18 + 162*k) * g[k] * w0 ** k for k in range(h + 1))
    Z0 = sum(comb(p-1, m) * (-t) ** m / Fr(2*m + 1) for m in range(p))
    v = [Fr(81) ** (j+1-p) * 2 ** j * t ** j * factorial(j) * comb(p-1, j) / dfact(2*j+1) for j in range(p)]
    DV = sum((1 + 9*k) * g[k] * w0 ** k * sum(v[:k]) for k in range(h + 1))
    Sg = sum(beta[k] * (-1) ** k * comb(p-1, k) for k in range(h + 1))
    return Slo == p * Fr(comb(2*p-1, p-1), 4 ** (p-1)) * (Z0 * Tlo - 18 * DV - Fr(81) ** (1-p) * Sg)


def identities(N=30):
    H = lambda n: sum(Fr(1, i) for i in range(1, n + 1))
    O = lambda n: sum(Fr(1, 2*r + 1) for r in range(n))
    ok = True
    for n in range(N):
        a = [(-1) ** i * comb(n, i) * comb(n + i, i) for i in range(n + 1)]
        ok &= sum(a[i] * H(i) for i in range(n + 1)) == 2 * (-1) ** n * H(n)
        ok &= sum(a[i] * O(i) for i in range(n + 1)) == 2 * (-1) ** n * sum(Fr(1, l) for l in range(1, n + 1, 2))
        ok &= sum(Fr((-1) ** i * comb(n, i) * comb(n + 1 + i, i), 2*i + 1) for i in range(n + 1)) == Fr(1 + (-1) ** n, 2 * (n + 1))
    return ok


if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    print('exact V-form, p = 7, 11, 13, 17:', all(exact_vform(p) for p in (7, 11, 13, 17)))
    print('binomial-harmonic identities (n < 30):', identities())
    PS = list(primerange(7, PMAX)); n = [0] * 6
    for p in PS:
        P4 = p ** 4; P2 = p * p; chi = kr(-3, p); e5 = kr(5, p)
        q2, q3, q5 = (fq(l, p, p) for l in (2, 3, 5)); b5 = b5f(5, p)
        d = vform(p, P4); Hh = halves(p)
        n[0] += d['Slo'] == Hh['S_lo']
        n[1] += (e5 * d['K'] - md(Fr(1, 18), p) * (-36*q2 + 36*q3 - 9*q5 + b5)) % p == 0
        n[2] += (d['Sg'] - chi * (1 + p * (md(Fr(2, 3), p) * q2 + 3*q3))) % P2 == 0
        h = (p - 1) // 2; m = p // 3; G = 0
        for j in range(m + 1, h + 1):
            u = 1
            for i in range(1, m + 1): u = u * (j - i) * pow(j + i, -1, p) % p
            G = (G + u * pow(j, -1, p)) % p
        n[3] += (G - 2*q2) % p == 0
        n[4] += (d['DV'] - chi * p * md(Fr(1, 270), p) * (20*q2 + 27*q3 + 5*q5 + 15*b5)) % P2 == 0
        LO = (Hh['S_lo'] - pow(md(Fr(80, 81), P4), h, P4) * Hh['T_lo']) % P4
        Q2, Q3, Q5 = (fq(l, p, P2) for l in (2, 3, 5))
        tgt = chi * (-p + P2 * (md(-36, p) * Q2 + md(Fr(176, 5), p) * Q3 + md(Fr(-28, 3), p) * Q5))
        n[5] += (LO - tgt) % p ** 3 == 0
    N = len(PS)
    print(f'(1) V-form of S_lo mod p^4: {n[0]}/{N}   (primes 7 <= p < {PMAX})')
    print(f'(2) K law: {n[1]}/{N}')
    print(f'(3) Sigma law mod p^2: {n[2]}/{N};  Gamprime == 2 q2: {n[3]}/{N}')
    print(f'(4) (delta) law for D_V mod p^2: {n[4]}/{N}')
    print(f'(5) LO mod p^3 (p^2 digit): {n[5]}/{N}')
