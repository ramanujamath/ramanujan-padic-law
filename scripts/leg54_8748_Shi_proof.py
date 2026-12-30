"""Leg54 at z = 1/8748 (SERIES index 61): the p^2 term of the upper half S_hi (brief B, round 1).

Notation: h = (p-1)/2, y = 108z = 1/81, t = 80/81, w0 = -1/8640, g_k = C(2k,k)^2 C(3k,k), chi = chi_{-3}(p),
S_hi = sum_{h<k<p} (-1)^k g_k E_p(k),  T_hi = sum_{h<k<p} (18+162k) g_k w0^k,  G_j = g_{p-j}/p^2 (p/3 < j <= h),
c_r = C(h,r) 80^{-r}.  Checks, at every prime 19 <= p < PMAX (exact integer arithmetic mod p^3, resp. mod p):

 (1) prop:leg8748Shi2, first form:
     (S_hi - t^h T_hi)/p^2 == -w0 sum_{p/3<j<=h} G_j w0^{-j} sum_{r=j}^{h} c_r (19 - 162 j + 162 r)   (mod p),
     computed from S_hi, T_hi mod p^3 directly (t^h taken exactly mod p^3);
 (2) the ingredients: C(3j,j)/p == 1/(j C(j-1,3j-p)), G_j == 6/(j^3 g_j/p)  (p/3 < j <= h, mod p);
     the beta identity sum_{m<j} C(h-j+m,m) Y^m = sum_{r<j} C(h,r) Y^r (1-Y)^{j-1-r} (exact, as polynomials, p < 60);
     the Gosper step sum_{r=j}^h c_r (162r+1) == 160 j c_j (mod p);
 (3) prop:leg8748Shi2, second form: the same == -w0 (960 s1 + D2), with
     s1 = sum_{p/3<j<=h} 27^j C(j-1,3j-p)/(j C(2j,j)),  D2 = sum_{p/3<j<=h} (18-162j) G_j w0^{-j} sum_{r=j}^h c_r;
     and s1 == -2 chi sum_{t<p/6} (5/6)_t (7/6)_t / ((3/2)_t)^2  (mod p);
 (4) lem:leg8748s1 (proved), with S(a) = sum_{u<h} (a)_u (2-a)_u / ((3/2)_u)^2 as a function of a in F_p:
     a S(a+1) - (1-a) S(a) == 1/(2a-1) for every a in F_p, 2a != 1 (checked for all a at p < 120);
     Leibniz sum A = sum_{i<=n} (-1)^i/(2i+1) == -(-1/p) q_p(2)/2 (2n+1 the largest odd number < p/3);
     the class sums sum_{j<p, j=9 (12)} 1/j - sum_{j<p, j=3 (12)} 1/j == (-1/p) q_p(2)/6 and Lehmer's
     H_[p/3] == -3/2 q_p(3), H_[p/6] == -2 q_p(2) - 3/2 q_p(3);  S(5/6) == -3 q_p(2);  s1 == 6 chi q_p(2);
 (5) obs:leg8748Shi2 (fitted): D2 == chi (-9216 q_p(2) + 2880 q_p(5)),
     hence (S_hi - t^h T_hi)/p^2 == chi (-2/5 q_p(2) + 1/3 q_p(5))  (mod p).
Usage: python3 scripts/leg54_8748_Shi_proof.py [PMAX]   (default 400)"""
import sys
from fractions import Fraction as Fr
from math import comb, factorial

def primes(a, b):
    s = bytearray([1]) * b; s[0:2] = b'\x00\x00'
    for i in range(2, int(b ** .5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(a, b) if s[i]]
def leg(a, p): a %= p; return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)
def md(x, M): x = Fr(x); return x.numerator * pow(x.denominator, -1, M) % M
def fq(l, p): return (pow(l, p - 1, p * p) - 1) // p % p

def upper_digits(p):
    """S_hi/p^2 and T_hi/p^2 and (S_hi - t^h T_hi)/p^2 mod p, from S_hi, T_hi mod p^3."""
    P = p ** 3; h = (p - 1) // 2
    z = md(Fr(1, 8748), P); w0 = md(Fr(-1, 8640), P); i2 = md(Fr(1, 2), P)
    g = [1]
    for k in range(p - 1):
        g.append(g[-1] * (2*k+2) * (2*k+1) * (3*k+3) * (3*k+2) * (3*k+1) * pow((k+1) ** 5, -1, P) % P)
    S = T = 0
    for k in range(h + 1, p):
        c = 1; zn = pow(z, k, P); E = 0
        for n in range(k, p):
            if n > k: c = c * (2*n - 1) % P * i2 % P * pow(n - k, -1, P) % P * 108 % P; zn = zn * z % P
            E = (E + (17 + 160*n) * c * zn) % P
        S = (S + (-1) ** k * g[k] * E) % P
        T = (T + (18 + 162*k) * g[k] * pow(w0, k, P)) % P
    th = pow(md(Fr(80, 81), P), h, P)
    D = (S - th * T) % P
    assert S % p**2 == 0 and T % p**2 == 0
    return S // p**2 % p, T // p**2 % p, D // p**2 % p

def pieces(p):
    h = (p - 1) // 2; w0 = md(Fr(-1, 8640), p); iw = pow(w0, -1, p); i80 = pow(80, -1, p)
    js = range(p // 3 + 1, h + 1)
    ok2 = True
    G = {}
    for j in js:
        gj = comb(2*j, j) ** 2 * comb(3*j, j); gpj = comb(2*(p-j), p-j) ** 2 * comb(3*(p-j), p-j)
        assert gj % p == 0 and gj % p**2 and gpj % p**2 == 0 and gpj % p**3
        G[j] = gpj // p**2 % p
        ok2 &= comb(3*j, j) // p % p == pow(j * comb(j-1, 3*j-p), -1, p)
        ok2 &= G[j] == 6 * pow(j**3 * (gj // p), -1, p) % p
    c = [comb(h, r) * pow(i80, r, p) % p for r in range(h + 1)]
    tail = [0] * (h + 2); tail1 = [0] * (h + 2)
    for r in range(h, -1, -1):
        tail[r] = (tail[r+1] + c[r]) % p; tail1[r] = (tail1[r+1] + c[r] * (162*r + 1)) % p
    for j in js: ok2 &= tail1[j] == 160 * j * c[j] % p
    first = (-w0 * sum(G[j] * pow(iw, j, p) * sum(c[r] * (19 - 162*j + 162*r) for r in range(j, h + 1)) for j in js)) % p
    s1 = sum(pow(27, j, p) * comb(j-1, 3*j-p) * pow(j * comb(2*j, j), -1, p) for j in js) % p
    D2 = sum((18 - 162*j) * G[j] * pow(iw, j, p) * tail[j] for j in js) % p
    tf = 0; term = 1
    for tt in range(h):
        tf = (tf + term) % p
        if tt < h - 1: term = term * md(Fr(5, 6) + tt, p) * md(Fr(7, 6) + tt, p) * pow(md(Fr(3, 2) + tt, p) ** 2, -1, p) % p
    ok3t = s1 == (-2 * leg(-3, p) * tf) % p
    return ok2, first, s1, D2, ok3t, tf

def Sa(a, p):
    h = (p - 1) // 2; tot = 0; term = 1
    for u in range(h):
        tot = (tot + term) % p
        if u < h - 1: term = term * (a + u) % p * (2 - a + u) % p * pow(md(Fr(3, 2) + u, p) ** 2, -1, p) % p
    return tot

def lemma_s1(p, tf, full=False):
    h = (p - 1) // 2; ok = True
    if full:
        v = [Sa(a, p) for a in range(p)]
        for a in range(p):
            if (2*a - 1) % p: ok &= (a * v[(a+1) % p] - (1 - a) * v[a]) % p == pow(2*a - 1, -1, p)
    H = lambda n: sum(pow(k, -1, p) for k in range(1, n + 1)) % p
    q2, q3 = fq(2, p), fq(3, p); eps = leg(-1, p)
    ok &= H(p // 3) == md(Fr(-3, 2), p) * q3 % p
    ok &= H(p // 6) == (-2 * q2 - md(Fr(3, 2), p) * q3) % p
    cls = (sum(pow(j, -1, p) for j in range(9, p, 12)) - sum(pow(j, -1, p) for j in range(3, p, 12))) % p
    ok &= cls == eps * q2 * md(Fr(1, 6), p) % p
    n = (p - 7) // 6 if p % 6 == 1 else (p - 5) // 6
    A = sum((-1) ** i * pow(2*i + 1, -1, p) for i in range(n + 1)) % p
    ok &= 2*n + 1 == max(m for m in range(1, p // 3 + 1, 2))
    ok &= A == (-eps * q2 * md(Fr(1, 2), p)) % p
    ok &= Sa(2 + n, p) == (-1) ** n * A * pow(n + 1, -1, p) % p
    ok &= Sa(md(Fr(5, 6), p), p) == tf == (-3 * q2) % p
    return ok

def beta_identity(Nmax=60):
    """exact polynomial identity sum_{m<j} C(h-j+m,m) Y^m = sum_{r<j} C(h,r) Y^r (1-Y)^{j-1-r}, 1 <= j <= h < Nmax"""
    from sympy import symbols, expand
    Y = symbols('Y'); n = 0
    for h in range(1, Nmax // 4):
        for j in range(1, h + 1):
            assert expand(sum(comb(h-j+m, m) * Y**m for m in range(j)) - sum(comb(h, r) * Y**r * (1-Y)**(j-1-r) for r in range(j))) == 0
            n += 1
    return n

if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    PS = primes(19, PMAX)
    print(f'beta identity: {beta_identity()} exact cases checked')
    cnt = dict(form1=0, ingr=0, form2=0, tform=0, lemma_s1=0, s1=0, D2=0, law=0)
    for p in PS:
        Sd, Td, Dd = upper_digits(p)
        ok2, first, s1, D2, ok3t, tf = pieces(p)
        cnt['lemma_s1'] += lemma_s1(p, tf, full=p < 120)
        chi = leg(-3, p); w0 = md(Fr(-1, 8640), p); q2, q5 = fq(2, p), fq(5, p)
        cnt['form1'] += Dd == first
        cnt['ingr'] += ok2
        cnt['form2'] += Dd == (-w0 * (960 * s1 + D2)) % p
        cnt['tform'] += ok3t
        cnt['s1'] += s1 == 6 * chi * q2 % p
        cnt['D2'] += D2 == chi * (-9216 * q2 + 2880 * q5) % p
        cnt['law'] += Dd == chi * (md(Fr(-2, 5), p) * q2 + md(Fr(1, 3), p) * q5) % p
    for k, v in cnt.items(): print(f'{k}: {v}/{len(PS)} primes 19 <= p < {PMAX}')
