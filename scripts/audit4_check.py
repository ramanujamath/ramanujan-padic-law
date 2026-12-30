#!/usr/bin/env python3
"""Fourth audit (wave 7, task 1, brief notes/handoff_2026-12-30h_1_audit4_row3.md).

Independent re-check of the AG-free block of sec/digits.tex: prop:halfsplitS2direct (partner points
z = 4 and z = -8), prop:halfsplitRow4 (lower half of Row 4), and of the literature statements they use,
including the two statements found by this audit:
  * Mao, Acta Math. Sin. (Engl. Ser.) 40 (2024) 1015-1028 (arXiv:1910.09983), Theorem 1.5:
        sum_{k<p} (6k+1) C(2k,k)^3/(-512)^k == (-2/p) p + (p^3/16) E_{p-3}(1/4)   (mod p^4), p > 3,
    i.e. the FULL Row 3 law (E_{p-3}(1/4) = 4^{3-p} L(3-p, chi_-8)).
  * Sun, Sci. China Math. 54 (2011), Conjecture 5.1(ii), last display (proved by Mao, arXiv:1911.01790,
    Remark 1.2, from Mao's Theorems 1.1 and 1.5):
        sum_{k<=h} (3k+1) C^3/(-8)^k == 4 (2/p) sum_{k<p} (6k+1) C^3/(-512)^k - 3 (-1/p) p  (mod p^4).
  * Sun, Sci. China Math. 54 (2011), Conjecture 5.1(ii), a = 1 of the last display:
        sum_{k<p} (3k+1) C^3/16^k == p + (7/6) p^4 B_{p-3}  (mod p^5)   (so == p mod p^4).

Part 1 (symbolic, sympy): the WZ relations F(n,k-1)-F(n,k) = G(n+1,k)-G(n,k) for
  (W1) Guillera-Zudilin's pair for their (10)  [GZdiv],
  (W3) the Chen-Xie-He pair                   [MaoWZ, (2.1)],
  (W4) Guillera's pair for (42k+5) as printed by Osburn-Zudilin,
  (Gp) the Gosper pair of lem:leg4032red(1): (a+1)f(a+1,s)-2(2a+1)f(a,s) = g(a,s+1)-g(a,s),
each written with Gamma functions, divided by F (resp. f) and simplified; a perturbed certificate must FAIL.
Part 2 (exact): W3 on 0<=n,k<=60 with integer binomials; beta_m of lem:leg4032red(1) for m<=40;
  E_n(1/4) = 4^{-n} L(-n,chi_-8) for even n<=60 (generalized Bernoulli numbers).
Part 3 (every prime 5 <= p < PMAX, exact rational arithmetic reduced mod p^k): see the tags below.

Usage: python3 scripts/audit4_check.py [PMAX]     output: data/anomalous/outside/audit4_check.txt
"""
import sys, os
from fractions import Fraction as Fr
from math import comb
from sympy import (primerange, euler, bernoulli, Rational, symbols, gamma, floor, Mul, Pow, expand, cancel,
                   together, factorint)

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
OUT = os.path.join(os.path.dirname(__file__), '..', 'data', 'anomalous', 'outside', 'audit4_check.txt')
lines = []
def say(s):
    print(s); lines.append(s)

# ---------------------------------------------------------------- Part 1: symbolic WZ checks
n, k, a, s = symbols('n k a s')
def gnorm(expr):
    """gamma(base + c) -> gamma(base + frac(c)) * rising factorial, so that shifted quotients cancel."""
    reps = {}
    for gm in expr.atoms(gamma):
        c, base = gm.args[0].as_coeff_Add()
        fl = floor(c); fr = c - fl
        g0 = gamma(base + fr)
        reps[gm] = (g0 * Mul(*[base + fr + i for i in range(int(fl))]) if fl >= 0
                    else g0 / Mul(*[base + fr - i for i in range(1, int(-fl) + 1)]))
    return expr.xreplace(reps)
T_, U_ = symbols('T_ U_', positive=True)
def lin(e):  # c^(a n + b k + d) -> c^d T^a U^b with T = c^n, U = c^k (bases split into primes first)
    ex = expand(e.exp); c0 = ex.subs({n: 0, k: 0, a: 0, s: 0})
    return e.base**c0 * T_**ex.coeff(n) * U_**ex.coeff(k)
def zero(rel):
    rel = gnorm(rel)
    rel = rel.replace(lambda e: e.is_Pow and e.base.is_Integer and e.base > 2 and not e.exp.is_Integer,
                      lambda e: Mul(*[Pow(q, m * e.exp) for q, m in factorint(e.base).items()]))
    rel = rel.replace(lambda e: e.is_Pow and e.base == 2 and e.exp.has(n, k), lin)
    rel = rel.replace(lambda e: e.is_Pow and e.base == -1 and e.exp.has(n, k), lambda e: (-1)**expand(e.exp))
    return cancel(together(rel)) == 0

def wz(F, G, tag, perturb=None):
    rel = (F(n, k - 1) - F(n, k) - G(n + 1, k) + G(n, k)) / F(n, k)
    ok = zero(rel)
    say(f'{tag} symbolic WZ relation / F simplifies to 0: {ok}')
    if perturb is not None:
        relb = (F(n, k - 1) - F(n, k) - perturb(n + 1, k) + perturb(n, k)) / F(n, k)
        say(f'{tag} negative control (perturbed G) rejected: {not zero(relb)}')
    return ok

# (W1) Guillera-Zudilin, proof of (10)
F1 = lambda n, k: (3*n + 2*k + 1) * gamma(Rational(1, 2) + n) / gamma(Rational(1, 2)) * (gamma(Rational(1, 2) + k + n) / gamma(Rational(1, 2) + k))**2 * 4**n / gamma(n + 1)**3
G1 = lambda n, k: -gamma(Rational(1, 2) + n) / gamma(Rational(1, 2)) * (gamma(Rational(1, 2) + k + n - 1) / gamma(Rational(1, 2) + k))**2 * 4**n / gamma(n)**3
G1b = lambda n, k: -gamma(Rational(1, 2) + n) / gamma(Rational(1, 2)) * (gamma(Rational(1, 2) + k + n - 1) / gamma(Rational(1, 2) + k))**2 * 4**n / gamma(n)**3 * Rational(9, 8)
wz(F1, G1, '(W1) GZ pair for (10)', G1b)

# (W3) Chen-Xie-He: binomials as Gamma quotients (generic n, k)
def B(x, y): return gamma(x + 1) / (gamma(y + 1) * gamma(x - y + 1))
F3 = lambda n, k: (-1)**n * (3*n - 2*k + 1) * B(2*n, n) * B(2*n - 2*k, n - k) * B(2*n - 2*k, n) / 2**(3*n - 2*k)
G3 = lambda n, k: (-1)**(n + 1) * n * B(2*n, n) * B(2*n - 2*k, n - k) * B(2*n - 2*k, n - 1) / 2**(3*n - 2*k)
G3b = lambda n, k: (-1)**(n + 1) * (n + 1) * B(2*n, n) * B(2*n - 2*k, n - k) * B(2*n - 2*k, n - 1) / 2**(3*n - 2*k)
wz(F3, G3, '(W3) Chen-Xie-He pair', G3b)

# (W4) Guillera's pair for (42k+5), as printed by Osburn-Zudilin; (1/2)_{n-k} via Gamma
P = lambda m: gamma(Rational(1, 2) + m) / gamma(Rational(1, 2))
F4 = lambda n, k: (84*n**2 - 56*n*k + 4*k**2 + 52*n - 12*k + 5) * (-1)**k * P(n) * P(n + k) * P(n - k)**2 / (16**n * gamma(n + 1)**2 * gamma(2*n - k + 2))
G4 = lambda n, k: 64*n**2 * (-1)**k * P(n) * P(n + k - 1) * P(n - k)**2 / (16**n * gamma(n + 1)**2 * gamma(2*n - k + 1))
G4b = lambda n, k: 63*n**2 * (-1)**k * P(n) * P(n + k - 1) * P(n - k)**2 / (16**n * gamma(n + 1)**2 * gamma(2*n - k + 1))
wz(F4, G4, '(W4) Guillera/Osburn-Zudilin pair for 42k+5', G4b)

# (Gp) Gosper pair of lem:leg4032red(1)
f = lambda a, s: (gamma(a + 1) / (gamma(s + 1) * gamma(a - s + 1)))**2
g = lambda a, s: f(a, s) * s**2 * (2*s - 3*a - 3) / (a + 1 - s)**2
relg = ((a + 1) * f(a + 1, s) - 2 * (2*a + 1) * f(a, s) - g(a, s + 1) + g(a, s)) / f(a, s)
say(f'(Gp) lem:leg4032red(1) Gosper relation / f simplifies to 0: {zero(relg)}')
gb = lambda a, s: f(a, s) * s**2 * (2*s - 3*a - 2) / (a + 1 - s)**2
relgb = ((a + 1) * f(a + 1, s) - 2 * (2*a + 1) * f(a, s) - gb(a, s + 1) + gb(a, s)) / f(a, s)
say(f'(Gp) negative control rejected: {not zero(relgb)}')

# ---------------------------------------------------------------- Part 2: exact checks
def Cb(x, y): return comb(x, y) if 0 <= y <= x else 0
def F3e(n, k): return Fr((-1)**n * (3*n - 2*k + 1) * Cb(2*n, n) * Cb(2*n - 2*k, n - k) * Cb(2*n - 2*k, n), 2**(3*n - 2*k)) if n >= k else Fr(0)
def G3e(n, k): return Fr((-1)**(n + 1) * n * Cb(2*n, n) * Cb(2*n - 2*k, n - k) * Cb(2*n - 2*k, n - 1), 2**(3*n - 2*k)) if n >= k else Fr(0)
ok = all(F3e(N, K - 1) - F3e(N, K) == G3e(N + 1, K) - G3e(N, K) for N in range(61) for K in range(1, 61))
say(f'(W3) exact on 0<=n<=60, 1<=k<=60 (binomials outside range = 0): {ok}')

def gbin(x, m):  # binom(x, m) for rational x
    r = Fr(1)
    for i in range(m):
        r = r * (x - i) / (i + 1)
    return r
ok = True
for m in range(1, 41):
    am = Fr(2*m + 1, 2)
    u = lambda mm: sum(gbin(Fr(2*mm - 1, 2), t)**2 for t in range(2*mm))
    P_ = sum(Fr((42*i + 5) * comb(2*i, i)**3, 4096**i) for i in range(m))
    ok &= P_ == Fr(32 * m * comb(2*m, m), 16**m) * u(m)
say(f'lem:leg4032red(1) P_(m-1) = 32 m C(2m,m) 16^-m u_m exactly for 1<=m<=40: {ok}')

def bpoly(m, x):  # Bernoulli polynomial B_m(x), exact
    bj = lambda j: Fr(-1, 2) if j == 1 else Fr(str(bernoulli(j)))  # B_1 = -1/2 (sympy >= 1.12 uses +1/2)
    return sum(Fr(comb(m, j)) * bj(j) * x**(m - j) for j in range(m + 1))
def chi8(r): return {1: 1, 3: 1, 5: -1, 7: -1}.get(r % 8, 0)
ok = True
for N in range(2, 61, 2):
    m = N + 1
    Bchi = Fr(8)**(m - 1) * sum(chi8(r) * bpoly(m, Fr(r, 8)) for r in range(1, 8))
    L = -Bchi / m
    En = Fr(str(euler(N, Rational(1, 4))))
    ok &= En == L / Fr(4)**N
say(f'(M) E_n(1/4) = 4^-n L(-n,chi_-8) exactly for even 2<=n<=60: {ok}')

# ---------------------------------------------------------------- Part 3: primes
def md(x, M): return x.numerator * pow(x.denominator, -1, M) % M
def leg(a_, p):
    r = pow(a_ % p, (p - 1)//2, p); return -1 if r == p - 1 else r
def H2poch(m):  # (1/2)_m
    r = Fr(1)
    for i in range(m): r *= Fr(1, 2) + i
    return r
def poch(x, m):
    r = Fr(1)
    for i in range(m): r *= x + i
    return r
lv8 = {}
with open(os.path.join(os.path.dirname(__file__), '..', 'data', 'lvals', 'odd_-8.txt')) as fh:
    for ln in fh:
        q, v = ln.split()[:2]; lv8[int(q)] = int(v)

fails = {}
def chk(tag, cond, p):
    if not cond: fails.setdefault(tag, []).append(p)
tags = []
count = 0
for p in primerange(5, PMAX):
    count += 1
    h = (p - 1)//2
    M4, M3 = p**4, p**3
    e = Fr(str(euler(p - 3)))
    e14 = Fr(str(euler(p - 3, Rational(1, 4))))
    Eint = md(e, p); E14 = md(e14, p)
    L8 = md(e14, p) * pow(16, -1, p) % p
    chi1, chi2, chim2 = leg(-1, p), leg(2, p), leg(-2, p)
    C = [comb(2*j, j) for j in range(p)]
    # literature and conversions
    chk('(conv) E_{p-3}(1/4) == 16 L(3-p,chi_-8) mod p (vs data/lvals/odd_-8.txt)', (E14 - 16*lv8[p]) % p == 0 if p in lv8 else True, p)
    s12 = sum(Fr(C[j], j) for j in range(1, h + 1)); s13 = sum(Fr(1, j*j*C[j]) for j in range(1, h + 1)); s14 = sum(Fr(4**j, j*j*C[j]) for j in range(1, h + 1))
    chk('(Sun 1.2) sum_{k<=h} C_k/k == -(-1/p)(8/3)pE mod p^2', md(s12 + chi1*Fr(8, 3)*p*e, p*p) == 0, p)
    chk('(Sun 1.3) sum 1/(k^2C_k) == (-1/p)(4/3)E mod p', md(s13 - chi1*Fr(4, 3)*e, p) == 0, p)
    chk('(Sun 1.4) sum 4^k/(k^2C_k) == (-1/p)4E mod p', md(s14 - chi1*4*e, p) == 0, p)
    stv = sum(Fr(1, j*j*comb(h, j)**2) for j in range(1, h + 1))
    chk('(Staver) sum C_k/k = (h+1)/3 C(2h+1,h) sum 1/(k^2 C(h,k)^2) exactly', s12 == Fr(h + 1, 3) * comb(2*h + 1, h) * stv, p)
    # (*) termwise
    for j in range(1, h + 1):
        js = h + 1 - j
        c1 = md(Fr((-4)**j, j*C[j]) - Fr((-4)**js, js*C[js]), p) == 0
        c2 = md(Fr(16**j, j*(2*j - 1)*C[j]) - 2*chi1*Fr(1, js*js*C[js]), p) == 0
        c3 = md(Fr(4**j, j*(2*j - 1)*C[j]) - Fr(chi1, 2)*Fr(4**js, js*js*C[js]), p) == 0
        if not (c1 and c2 and c3): chk('(*) the three reflections mod p', False, p); break
    # (a) Guillera-Zudilin cut
    F1e = lambda N, K: (3*N + 2*K + 1) * H2poch(N) * poch(Fr(1, 2) + K, N)**2 * Fr(4)**N / Fr(comb(1, 1) * __import__('math').factorial(N))**3
    G1e = lambda N, K: Fr(0) if N == 0 else -H2poch(N) * poch(Fr(1, 2) + K, N - 1)**2 * Fr(4)**N / Fr(__import__('math').factorial(N - 1))**3
    S_a = sum(Fr((3*j + 1) * C[j]**3, 16**j) for j in range(h + 1, p))
    A_ = sum(F1e(N, h) for N in range(h + 1, p)); B_ = sum(G1e(p, K) for K in range(1, h + 1)); C_ = sum(G1e(h + 1, K) for K in range(1, h + 1))
    chk('(a) cut identity S = A + B - C exactly', S_a == A_ + B_ - C_, p)
    chk('(a) A == 2(-1/p)p^3E mod p^4', md(A_ - 2*chi1*p**3*e, M4) == 0, p)
    chk('(a) B == 0 mod p^4', md(B_, M4) == 0, p)
    chk('(a) C == 4(-1/p)p^3E mod p^4', md(C_ - 4*chi1*p**3*e, M4) == 0, p)
    chk('(a) S_hi(4;3,1) == -2(-1/p)p^3E mod p^4', md(S_a + 2*chi1*p**3*e, M4) == 0, p)
    lo16 = sum(Fr((3*j + 1) * C[j]**3, 16**j) for j in range(h + 1))
    chk('(MaoZhang Thm 1.2) sum_{k<=h}(3k+1)C^3/16^k == p + 2(-1/p)p^3E mod p^4', md(lo16 - p - 2*chi1*p**3*e, M4) == 0, p)
    b3 = Fr(str(bernoulli(p - 3)))
    chk('(Sun 5.1(ii), a=1) sum_{k<p}(3k+1)C^3/16^k == p + (7/6)p^4B_{p-3} mod p^5', md(lo16 + S_a - p - Fr(7, 6)*p**4*b3, p**5) == 0, p)
    # (b) Chen-Xie-He
    full8 = sum(Fr((3*j + 1) * C[j]**3, (-8)**j) for j in range(p))
    chk('(b) sum_{n<p}F(n,0) = sum_{k<=h+1}G(p,k) exactly', full8 == sum(G3e(p, K) for K in range(1, h + 2)), p)
    chk('(b) G(p,h+1) == (-1/p)p mod p^4', md(G3e(p, h + 1) - chi1*p, M4) == 0, p)
    chk('(b) termwise G(p,k)/p^3 == (1/2)4^k/(k(2k-1)C_k) mod p', all(md(G3e(p, K) / p**3 - Fr(4**K, 2*K*(2*K - 1)*C[K]), p) == 0 for K in range(1, h + 1)), p)
    chk('(CXH) sum_{k<p}(3k+1)C^3/(-8)^k == (-1/p)p + p^3E mod p^4', md(full8 - chi1*p - p**3*e, M4) == 0, p)
    lo8 = sum(Fr((3*j + 1) * C[j]**3, (-8)**j) for j in range(h + 1))
    chk('(MaoWZ Thm 1.1) sum_{k<=h}(3k+1)C^3/(-8)^k == (-1/p)p + (p^3/4)(2/p)E_{p-3}(1/4) mod p^4', md(lo8 - chi1*p - Fr(p**3, 4)*chi2*e14, M4) == 0, p)
    # rows 2, 3
    lo256 = sum(Fr((6*j + 1) * C[j]**3, 256**j) for j in range(h + 1)); full256 = lo256 + sum(Fr((6*j + 1) * C[j]**3, 256**j) for j in range(h + 1, p))
    lo512 = sum(Fr((6*j + 1) * C[j]**3, (-512)**j) for j in range(h + 1)); full512 = lo512 + sum(Fr((6*j + 1) * C[j]**3, (-512)**j) for j in range(h + 1, p))
    chk('(Long Thm 3) Row 2 lower half == (-1/p)p mod p^4', md(lo256 - chi1*p, M4) == 0, p)
    chk('(MaoActa Thm 1.1) Row 3 lower half == (-2/p)p + (p^3/4)(2/p)E mod p^4', md(lo512 - chim2*p - Fr(p**3, 4)*chi2*e, M4) == 0, p)
    chk('(MaoActa Thm 1.5) Row 3 FULL sum == (-2/p)p + (p^3/16)E_{p-3}(1/4) mod p^4', md(full512 - chim2*p - Fr(p**3, 16)*e14, M4) == 0, p)
    chk('(Row 3 law) full sum == (-2/p)p + p^3 L(3-p,chi_-8) mod p^4', (md(full512 - chim2*p, M4) // M3 - L8) % p == 0 and md(full512 - chim2*p, M3) == 0, p)
    chk('(Row 2 law, MaoWen) full sum == (-1/p)p - p^3E mod p^4', md(full256 - chi1*p + p**3*e, M4) == 0, p)
    chk('(Sun 5.1(ii) last display; Mao 1911.01790 Rem 1.2) lo(-8) == 4(2/p)full(-512) - 3(-1/p)p mod p^4', md(lo8 - 4*chi2*full512 + 3*chi1*p, M4) == 0, p)
    U = lambda z, A, Bc: sum(Fr((A*j - Bc), j**3 * C[j]**3) * (Fr(64) / z)**j for j in range(1, h + 1))
    chk('(U2) mod p', md(U(Fr(1, 4), 6, 1) + 32*e, p) == 0, p)
    chk('(U4) mod p', md(U(Fr(-1, 8), 6, 1) + 64*L8 - 16*chi2*e, p) == 0, p)
    chk('(a) second form U_p(4;3,1) == -4(-1/p)E mod p', md(U(Fr(4), 3, 1) + 4*chi1*e, p) == 0, p)
    chk('(b) second form U_p(-8;3,1) == 4(2/p)L_-8 - E mod p', md(U(Fr(-8), 3, 1) - 4*chi2*L8 + e, p) == 0, p)
    # Row 4
    lo4096 = sum(Fr((42*j + 5) * C[j]**3, 4096**j) for j in range(h + 1))
    x = Fr(p, 2)
    Cs = [gbin(x, t) for t in range(p + 1)]
    Aq = Fr(1)
    for j in range(1, p): Aq *= 1 - Fr(p, 2*j)
    Es = [Cs[t] - Cs[p - t] for t in range(1, h + 1)]
    chk('(Row4 1) A = 2C_p = (-1)^h C(p-1,h)16^-h exactly', Aq == 2*Cs[p] == Fr((-1)**h * comb(p - 1, h), 16**h), p)
    chk('(Row4 1) S_lo = 4p C(p-1,h)16^-h sum C_s^2 exactly', lo4096 == 4*p*Fr(comb(p - 1, h), 16**h) * sum(c*c for c in Cs), p)
    chk('(Row4 1) S_lo = (-1)^h p A((2-A)^2+4+4 sum E_s^2) exactly', lo4096 == (-1)**h * p * Aq * ((2 - Aq)**2 + 4 + 4*sum(t*t for t in Es)), p)
    chk('(Row4 2 = Osburn-Zudilin (K.2)) S_lo == 5(-1/p)p mod p^4', md(lo4096 - 5*chi1*p, M4) == 0, p)
    Hp = sum(Fr(1, j) for j in range(1, p))
    chk('(Row4 3) S_lo == (-1/p)(5p - (3/4)p^2H_{p-1}) mod p^6', md(lo4096 - chi1*(5*p - Fr(3, 4)*p*p*Hp), p**6) == 0, p)
    chk('(Row4 3) S_lo == (-1/p)(5p + (1/4)p^4B_{p-3}) mod p^5', md(lo4096 - chi1*(5*p + Fr(1, 4)*p**4*b3), p**5) == 0, p)
    if p >= 7:
        chk('(Row4 3) E_s == (-1)^s p^2/(4s^2) mod p^3', all(md(Es[t - 1] - (-1)**t * Fr(p*p, 4*t*t), M3) == 0 for t in range(1, h + 1)), p)
        chk('(Row4 3) A == 1 - (p/4)H_{p-1} mod p^5', md(Aq - 1 + Fr(p, 4)*Hp, p**5) == 0, p)
    full4096 = lo4096 + sum(Fr((42*j + 5) * C[j]**3, 4096**j) for j in range(h + 1, p))
    chk('(Row4 full, Sun 1.4 / Hu-Mao) full == 5(-1/p)p - p^3E mod p^4', md(full4096 - 5*chi1*p + p**3*e, M4) == 0, p)

say(f'primes 5 <= p < {PMAX}: {count}')
alltags = sorted(set(t for t in fails))
if fails:
    for t, ps in fails.items(): say(f'FAIL {t}: {ps[:10]}')
else:
    say('Part 3: every check passed at every prime (tags: Sun 1.2-1.4, Staver, (*), (a) cut + A,B,C + S_hi + both forms, '
        'MaoZhang Thm 1.2, Sun 5.1(ii) a=1 mod p^5, (b) exact sum + G(p,h+1) + termwise + CXH + both forms, MaoWZ Thm 1.1, '
        'Long Thm 3, MaoActa Thms 1.1 and 1.5, Row 3 law with L(3-p,chi_-8), Row 2 law, Sun 5.1(ii) last display, '
        '(U2), (U4), conversion E_{p-3}(1/4) == 16 L vs data/lvals, Row 4 (1) three exact forms, (2), (3) mod p^6 and p^5, '
        'E_s mod p^3, A mod p^5, Row 4 full law)')
with open(OUT, 'w') as fh:
    fh.write('\n'.join(lines) + '\n')
