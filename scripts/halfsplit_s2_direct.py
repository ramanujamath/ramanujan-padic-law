"""Checks for prop:halfsplitS2direct: (U2) and (U4) without [Jha] (AG-free task 2, brief
notes/handoff_2026-12-30f_2_rows23_upsidedown.md).

Notation (sec/digits.tex, lem:halftop, lem:s2refl, prop:halfsplitS2):
  h = (p-1)/2, C_k = binom(2k,k), a_k = C_k^3/64^k,
  S_hi(z;A,B) = sum_{h<k<p} (Ak+B) a_k z^k,  U_p(z;A,B) = sum_{j<=h} (Aj-B)(64/z)^j/(j^3 C_j^3).
  E = E_{p-3} (Euler number), L_D = L(3-p, chi_D) mod p.

Part I, z = 4 (partner of Row 2), Guillera-Zudilin's WZ pair
    F(n,k) = (3n+2k+1)(1/2)_n(1/2+k)_n^2 4^n/n!^3,   G(n,k) = -(1/2)_n(1/2+k)_{n-1}^2 4^n/(n-1)!^3  (G(0,k)=0):
 (W1) F(n,k-1)-F(n,k) = G(n+1,k)-G(n,k)  symbolically (sympy, as Gamma quotients) and exactly on 0<=n<=12, 1<=k<=12.
 (W2) the cut identity S_hi(4;3,1) = A + B - C exactly, A = sum_{h<n<p} F(n,h), B = sum_{k<=h} G(p,k), C = sum_{k<=h} G(h+1,k).
 (A)  termwise: F(h+j,h)/p^3 == (3/4)(-1/p) 16^j/(j(2j-1)C_j) and 16^j/(j(2j-1)C_j) == 2(-1/p)/(i^2 C_i), i = h+1-j (mod p);
      so A == (3/2) p^3 Sigma_1, Sigma_1 = sum_{i<=h} 1/(i^2 C_i).
 (B)  termwise G(p,k)/p^3 == -(p-1)!^{-3}... (stated form: == g_p/(2k-1)^2 with g_p independent of k), and B == 0 (mod p^4).
 (C)  termwise G(h+1,k)/p^3 == -(1/2)(-1/p) 16^k/(k^2 C_k^2) (mod p); Staver's identity exactly; C == 4(-1/p) p^3 E (mod p^4).
 (S)  Sun [SunEul, Thm 1.1]: (1.2) sum_{k<=h} C_k/k == (-1)^{(p+1)/2}(8/3) p E (mod p^2); (1.3) Sigma_1 == (-1/p)(4/3) E;
      (1.4) sum_{k<=h} 4^k/(k^2 C_k) == (-1/p) 4E (mod p).  Morley: C(p-1,h) == (-1/p) 4^{p-1} (mod p^3).
 (R2) consequences: S_hi(4;3,1) == -2(-1/p) p^3 E (mod p^4); U_p(4;3,1) == -4(-1/p)E; (U2); Row 2 upper half
      == -p^3 E and, with Long, Row 2 full law S_p(1/4;6,1) == (-1/p)p - p^3 E (mod p^4) [= Jha Row 2 = Mao-Wen].
      With Mao-Zhang's lower half S_lo(4;3,1) == p + 2(-1/p)p^3 E: full sum sum_{k<p}(3k+1)C_k^3/16^k == p (mod p^4).
Part II, z = -8 (partner of Row 3), the WZ pair of Chen-Xie-He used by Mao [arXiv:1911.01790]
    F(n,k) = (-1)^n(3n-2k+1)C(2n,n)C(2n-2k,n-k)C(2n-2k,n)/2^{3n-2k},  G(n,k) = (-1)^{n+1} n C(2n,n)C(2n-2k,n-k)C(2n-2k,n-1)/2^{3n-2k}:
 (W3) WZ relation symbolically for n >= k and exactly on 0<=n,k<=14 (binomials with negative lower or too large lower index = 0).
 (W4) full sum S_p(-8;3,1) = sum_{k=1}^{h+1} G(p,k) exactly; G(p,k) = 0 for k > h+1.
 (F)  G(p,h+1) == (-1/p) p (mod p^4); termwise G(p,k)/p^3 == (1/2)4^k/(k(2k-1)C_k) == (1/4)(-1/p)4^i/(i^2 C_i), i=h+1-k (mod p);
      full sum == (-1/p) p + p^3 E (mod p^4)  [Chen-Xie-He's congruence].
 (M)  Mao [arXiv:1911.01790, Thm 1.1]: S_lo(-8;3,1) == (-1/p)p + (p^3/4)(2/p) E_{p-3}(1/4) (mod p^4);
      E_n(1/4) = 4^{-n} L(-n,chi_{-8}) exactly for even n <= 40, so E_{p-3}(1/4) == 16 L_{-8} (mod p).
 (R3) consequences: S_hi(-8;3,1) == p^3(E - 4(2/p)L_{-8}); U_p(-8;3,1) == 4(2/p)L_{-8} - E; (U4); Row 3 upper half and,
      with Mao [MaoActa], Row 3 full law S_p(-1/8;6,1) == (-2/p)p + p^3 L_{-8} (mod p^4) [= Jha Row 3].
Usage: python3 scripts/halfsplit_s2_direct.py [PMAX]     output: data/anomalous/outside/halfsplit_s2_direct.txt
"""
import sys, os
from fractions import Fraction as Fr
from math import comb
from sympy import primerange, euler, bernoulli, Rational, symbols, gamma, gammasimp, simplify, expand_func
from sympy import kronecker_symbol as kr

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
OUT = os.path.join(ROOT, 'data', 'anomalous', 'outside', 'halfsplit_s2_direct.txt')
lines = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    lines.append(s)


def md(x, M):
    x = Fr(x)
    return x.numerator * pow(x.denominator, -1, M) % M


def vp(x, p):
    x = Fr(x)
    if x == 0:
        return 10**9
    n, d, c = x.numerator, x.denominator, 0
    while n % p == 0:
        n //= p; c += 1
    while d % p == 0:
        d //= p; c -= 1
    return c


def lval(D, p):
    """L(3-p, chi_D) mod p via B_{m,chi} == (1/(f p)) sum_{n<=fp} chi(n) n^m (mod p), m = p-2 (as in halfsplit_s2_proof.py)."""
    f, m, M = abs(D), p - 2, p * p
    S = 0
    for n in range(1, f * p + 1):
        c = kr(D, n)
        if c:
            S = (S + c * pow(n, m, M)) % M
    assert S % p == 0
    B = (S // p) * pow(f, -1, p) % p
    return (-B * pow(m, -1, p)) % p


def poch(a, n):
    r = Fr(1)
    for i in range(n):
        r *= a + i
    return r


H2 = Fr(1, 2)


def F1(n, k): return (3*n + 2*k + 1) * poch(H2, n) * poch(H2 + k, n)**2 * Fr(4)**n / poch(Fr(1), n)**3
def G1(n, k): return Fr(0) if n == 0 else -poch(H2, n) * poch(H2 + k, n - 1)**2 * Fr(4)**n / poch(Fr(1), n - 1)**3


def Cb(a, b): return comb(a, b) if 0 <= b <= a else 0
def F3(n, k): return Fr((-1)**n * (3*n - 2*k + 1) * Cb(2*n, n) * Cb(2*n - 2*k, n - k) * Cb(2*n - 2*k, n), 2**(3*n - 2*k)) if n >= k else Fr(0)
def G3(n, k): return Fr((-1)**(n + 1) * n * Cb(2*n, n) * Cb(2*n - 2*k, n - k) * Cb(2*n - 2*k, n - 1), 2**(3*n - 2*k)) if n >= k else Fr(0)


# ---------- symbolic WZ checks ----------
n, k = symbols('n k', integer=True, nonnegative=True)
P = lambda a, m: gamma(a + m) / gamma(a)
F1s = lambda n, k: (3*n + 2*k + 1) * P(Rational(1, 2), n) * P(Rational(1, 2) + k, n)**2 * 4**n / gamma(n + 1)**3
G1s = lambda n, k: -P(Rational(1, 2), n) * P(Rational(1, 2) + k, n - 1)**2 * 4**n / gamma(n)**3
r1 = sum(gammasimp(t / F1s(n, k)) for t in (F1s(n, k - 1), -F1s(n, k), -G1s(n + 1, k), G1s(n, k)))  # each ratio rational
say('(W1) symbolic: (F(n,k-1)-F(n,k)-G(n+1,k)+G(n,k))/F(n,k) simplifies to', simplify(expand_func(gammasimp(r1))))
ok = all(F1(a, b - 1) - F1(a, b) == G1(a + 1, b) - G1(a, b) for a in range(13) for b in range(1, 13))
say('(W1) exact on 0<=n<=12, 1<=k<=12:', ok)
# pair 3 as Gamma quotients (n >= k region): binom(2n-2k, n) = Gamma(2n-2k+1)/(Gamma(n+1)Gamma(n-2k+1))
bn = lambda a, b: gamma(a + 1) / (gamma(b + 1) * gamma(a - b + 1))
F3s = lambda n, k: (-1)**n * (3*n - 2*k + 1) * bn(2*n, n) * bn(2*n - 2*k, n - k) * bn(2*n - 2*k, n) / 2**(3*n - 2*k)
G3s = lambda n, k: (-1)**(n + 1) * n * bn(2*n, n) * bn(2*n - 2*k, n - k) * bn(2*n - 2*k, n - 1) / 2**(3*n - 2*k)
r3 = sum(gammasimp(t / F3s(n, k)) for t in (F3s(n, k - 1), -F3s(n, k), -G3s(n + 1, k), G3s(n, k)))
say('(W3) symbolic (generic n,k): relation/F(n,k) simplifies to', simplify(expand_func(gammasimp(r3))))
ok = all(F3(a, b - 1) - F3(a, b) == G3(a + 1, b) - G3(a, b) for a in range(15) for b in range(1, 15))
say('(W3) exact on 0<=n<=14, 1<=k<=14 (incl. n<k, binomials outside range = 0):', ok)
# Euler polynomial identity
x = symbols('x')
okE = True
for m_ in range(2, 41, 2):
    mm = m_ + 1
    Bchi = 8**(mm - 1) * sum(c * bernoulli(mm, Rational(a, 8)) for a, c in {1: 1, 3: 1, 5: -1, 7: -1}.items())
    okE &= (euler(m_, Rational(1, 4)) == Rational(1, 4**m_) * (-Bchi / mm))
say('(M) E_n(1/4) = 4^{-n} L(-n,chi_{-8}) exactly for even 2<=n<=40:', okE)

# ---------- prime loop ----------
fails = {}
def chk(tag, cond, p):
    if not cond:
        fails.setdefault(tag, []).append(p)

count = 0
for p in primerange(5, PMAX):
    count += 1
    h = (p - 1) // 2
    M1, M4 = p, p**4
    E = int(euler(p - 3)) % p
    L4, L8 = lval(-4, p), lval(-8, p)
    c1, c2, cm2 = kr(-1, p), kr(2, p), kr(-2, p)
    Cs = [comb(2*j, j) for j in range(p)]
    chk('E=2L4', (E - 2*L4) % p == 0, p)
    # Sun's three congruences and Morley
    s12 = sum(Fr(Cs[j], j) for j in range(1, h + 1))
    chk('Sun(1.2)', (md(s12, p*p) - (-c1) * md(Fr(8, 3) * p * E, p*p)) % (p*p) == 0, p)
    Sig1 = sum(Fr(1, j*j*Cs[j]) for j in range(1, h + 1))
    chk('Sun(1.3)', (md(Sig1, p) - c1 * md(Fr(4, 3) * E, p)) % p == 0, p)
    Sig4 = sum(Fr(4**j, j*j*Cs[j]) for j in range(1, h + 1))
    chk('Sun(1.4)', (md(Sig4, p) - c1 * 4 * E) % p == 0, p)
    chk('Morley', (comb(p - 1, h) - c1 * pow(4, p - 1, p**3)) % p**3 == 0, p)
    # ---- Part I ----
    A = sum(F1(m, h) for m in range(h + 1, p))
    B = sum(G1(p, j) for j in range(1, h + 1))
    Cc = sum(G1(h + 1, j) for j in range(1, h + 1))
    Shi4 = sum((3*m + 1) * Fr(Cs[m]**3, 16**m) for m in range(h + 1, p))
    chk('W2 cut identity', Shi4 == A + B - Cc, p)
    for j in range(1, h + 1):
        t = F1(h + j, h)
        chk('A val', vp(t, p) >= 3, p)
        chk('A term', (md(t / p**3, p) - md(Fr(3, 4) * c1 * Fr(16**j, j * (2*j - 1) * Cs[j]), p)) % p == 0, p)
        i = h + 1 - j
        chk('A refl', (md(Fr(16**j, j * (2*j - 1) * Cs[j]), p) - md(2 * c1 * Fr(1, i*i*Cs[i]), p)) % p == 0, p)
    chk('A', (md(A, M4) - md(Fr(3, 2) * p**3 * Sig1, M4)) % M4 == 0, p)
    gp = None
    for j in range(1, h + 1):
        t = G1(p, j)
        chk('B val', vp(t, p) >= 3, p)
        val = md(t / p**3, p) * (2*j - 1)**2 % p
        gp = val if gp is None else gp
        chk('B term const/(2k-1)^2', val == gp, p)
    chk('B', md(B, M4) == 0, p)
    S16 = sum(Fr(16**j, j*j*Cs[j]**2) for j in range(1, h + 1))
    for j in range(1, h + 1):
        t = G1(h + 1, j)
        chk('C val', vp(t, p) >= 3, p)
        chk('C term', (md(t / p**3, p) - md(Fr(-1, 2) * c1 * Fr(16**j, j*j*Cs[j]**2), p)) % p == 0, p)
    stav = sum(Fr(1, j*j*comb(h, j)**2) for j in range(1, h + 1))
    chk('Staver', s12 == Fr(h + 1, 3) * comb(2*h + 1, h) * stav, p)
    chk('S16', (md(S16, p) + 8 * E) % p == 0, p)
    chk('C', (md(Cc, M4) - md(4 * c1 * p**3 * E, M4)) % M4 == 0, p)
    chk('R2 Shi(4)', (md(Shi4, M4) + 2 * c1 * p**3 * E) % M4 == 0, p)
    U4 = sum(Fr((3*j - 1) * 16**j, j**3 * Cs[j]**3) for j in range(1, h + 1))
    chk('R2 V2: U_p(4;3,1)', (md(U4, p) + 4 * c1 * E) % p == 0, p)
    U2 = sum(Fr((6*j - 1) * 256**j, j**3 * Cs[j]**3) for j in range(1, h + 1))
    chk('R2 (U2)', (md(U2, p) + 64 * L4) % p == 0, p)
    hi2 = sum((6*m + 1) * Fr(Cs[m]**3, 256**m) for m in range(h + 1, p))
    lo2 = sum((6*m + 1) * Fr(Cs[m]**3, 256**m) for m in range(h + 1))
    chk('R2 Row2 upper', (md(hi2, M4) + p**3 * E) % M4 == 0, p)
    chk('Long', (md(lo2, M4) - c1 * p) % M4 == 0, p)
    chk('R2 Row2 full', (md(lo2 + hi2, M4) - c1 * p + p**3 * E) % M4 == 0, p)
    lo16 = sum((3*m + 1) * Fr(Cs[m]**3, 16**m) for m in range(h + 1))
    chk('MaoZhang lower(1/16)', (md(lo16, M4) - p - 2 * c1 * p**3 * E) % M4 == 0, p)
    chk('cor full(1/16) == p', (md(lo16 + Shi4, M4) - p) % M4 == 0, p)
    # ---- Part II ----
    full8 = sum((3*m + 1) * Fr(Cs[m]**3, (-8)**m) for m in range(p))
    lo8 = sum((3*m + 1) * Fr(Cs[m]**3, (-8)**m) for m in range(h + 1))
    chk('W4 full = sum G(p,k)', full8 == sum(G3(p, j) for j in range(1, p)), p)
    chk('W4 G(p,k)=0 for k>h+1', all(G3(p, j) == 0 for j in range(h + 2, p)), p)
    chk('F G(p,h+1)', (md(G3(p, h + 1), M4) - c1 * p) % M4 == 0, p)
    for j in range(1, h + 1):
        t = G3(p, j)
        chk('F val', vp(t, p) >= 3, p)
        chk('F term', (md(t / p**3, p) - md(Fr(1, 2) * Fr(4**j, j * (2*j - 1) * Cs[j]), p)) % p == 0, p)
        i = h + 1 - j
        chk('F refl', (md(Fr(4**j, j * (2*j - 1) * Cs[j]), p) - md(Fr(1, 2) * c1 * Fr(4**i, i*i*Cs[i]), p)) % p == 0, p)
    chk('F full(-8)', (md(full8, M4) - c1 * p - p**3 * E) % M4 == 0, p)
    E14 = md(euler(p - 3, Rational(1, 4)), p)
    chk('M E(1/4)=16L8', (E14 - 16 * L8) % p == 0, p)
    chk('Mao lower(-8)', (md(lo8, M4) - c1 * p - md(Fr(p**3, 4) * c2 * E14, M4)) % M4 == 0, p)
    Shi8 = full8 - lo8
    chk('R3 Shi(-8)', (md(Shi8, M4) - p**3 * (E - 4 * c2 * L8)) % M4 == 0, p)
    W = sum(Fr((3*j - 1) * (-8)**j, j**3 * Cs[j]**3) for j in range(1, h + 1))
    chk('R3 V4: U_p(-8;3,1)', (md(W, p) - 4 * c2 * L8 + E) % p == 0, p)
    U4b = sum(Fr((6*j - 1) * (-512)**j, j**3 * Cs[j]**3) for j in range(1, h + 1))
    chk('R3 (U4)', (md(U4b, p) + 64 * (L8 - md(Fr(c2, 2) * L4, p))) % p == 0, p)
    hi3 = sum((6*m + 1) * Fr(Cs[m]**3, (-512)**m) for m in range(h + 1, p))
    lo3 = sum((6*m + 1) * Fr(Cs[m]**3, (-512)**m) for m in range(h + 1))
    chk('MaoActa', (md(lo3, M4) - cm2 * p - md(Fr(p**3, 4) * c2 * E, M4)) % M4 == 0, p)
    chk('R3 Row3 upper', (md(hi3, M4) - md(p**3 * (L8 - Fr(c2, 2) * L4), M4)) % M4 == 0, p)
    chk('R3 Row3 full', (md(lo3 + hi3, M4) - cm2 * p - p**3 * L8) % M4 == 0, p)

say(f'primes 5 <= p < {PMAX}: {count}')
if fails:
    for t, ps in fails.items():
        say('FAIL', t, ps[:10], len(ps))
else:
    say('every check passed at every prime (A, B, C, F termwise; all congruences mod p, p^2, p^3, p^4 as stated)')
with open(OUT, 'w') as f:
    f.write('\n'.join(lines) + '\n')
