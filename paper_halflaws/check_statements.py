#!/usr/bin/env python3
"""Exact checks of the displayed statements of halflaws.tex (pure Python, Fractions).

For every prime 5 <= p < PMAX (default 200) this checks, modulo the stated power of p:
  Lemma 3.1(b) (top range) for s = 2,3,4,6; Lemma 4.1(c) (reflection) at random (z,A,B);
  (U1)-(U4); the partner congruences at z = 4 and z = -8; the half laws and full laws of
  Rows 1-4; the exact formula and the mod p^6 law of the lower half of Row 4; the half laws
  of Row 11; the p^3 statement and the half laws of Row 12 (mod p^4, p >= 5).
Usage: python3 check_statements.py [PMAX]
"""
import sys, random
from fractions import Fraction as Fr
from math import comb

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 200
primes = [p for p in range(5, PMAX) if all(p % d for d in range(2, int(p**.5) + 1))]

def red(x, m):
    x = Fr(x)
    return x.numerator * pow(x.denominator, -1, m) % m

def poch(a, n):
    r = Fr(1)
    for i in range(n):
        r *= a + i
    return r

def leg(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1

# Bernoulli numbers and L(3-p, chi_D)
_B = [Fr(1)]
def bern(n):
    while len(_B) <= n:
        m = len(_B)
        _B.append(-sum(comb(m + 1, k) * _B[k] for k in range(m)) / Fr(m + 1))
    return _B[n]
def bpoly(n, x):
    return sum(comb(n, k) * bern(k) * Fr(x) ** (n - k) for k in range(n + 1))
CHI = {-4: (4, lambda a: [0, 1, 0, -1][a % 4]),
       -8: (8, lambda a: [0, 1, 0, 1, 0, -1, 0, -1][a % 8]),
       -3: (3, lambda a: [0, 1, -1][a % 3])}
def Lval(D, p):
    f, chi = CHI[D]
    n = p - 2
    Bn = Fr(f) ** (n - 1) * sum(chi(a) * bpoly(n, Fr(a, f)) for a in range(1, f + 1))
    return -Bn / n

def C(n):
    return comb(2 * n, n)

fails = []
def chk(name, lhs, rhs, m):
    if red(Fr(lhs) - Fr(rhs), m) != 0:
        fails.append((name, m))

counts = {}
for p in primes:
    h = (p - 1) // 2
    p4 = p ** 4
    L4, L8, L3 = Lval(-4, p), Lval(-8, p), Lval(-3, p)
    E = 2 * L4                    # E_{p-3} = 2 L(3-p, chi_-4) exactly
    q2 = Fr(pow(2, p - 1) - 1, p); q3 = Fr(pow(3, p - 1) - 1, p)
    a2 = [Fr(C(k) ** 3, 64 ** k) for k in range(p)]
    # Lemma 3.1(b): top range
    for s in (2, 3, 4, 6):
        J = p // s
        mu = Fr(s - 1, 2 * s * s)
        ak = lambda k: poch(Fr(1, 2), k) * poch(Fr(1, s), k) * poch(1 - Fr(1, s), k) / poch(1, k) ** 3
        for j in range(1, J + 1):
            chk(f"halftop(b) s={s}", ak(p - j), -mu * p ** 3 / (j ** 3 * ak(j)), p4)
    # reflection (c) at random data
    rng = random.Random(p)
    for _ in range(3):
        z = Fr(rng.choice([1, -1]) * rng.randint(1, 50), rng.randint(1, 50))
        if z.numerator % p == 0 or z.denominator % p == 0:
            continue
        A, B = rng.randint(-9, 9), rng.randint(-9, 9)
        Shi = lambda z, A, B: sum((A * k + B) * a2[k] * z ** k for k in range(h + 1, p))
        chk("refl(c)", Shi(z, A, B), -leg(-z.numerator * z.denominator, p) * z * Shi(1 / z, -A, B - Fr(A, 2)), p4)
    U = lambda z, A, B: sum(Fr((A * j - B) * Fr(64) ** j / z ** j, j ** 3 * C(j) ** 3) for j in range(1, h + 1))
    chk("U1", U(Fr(-1), 4, 1), 0, p)
    chk("U2", U(Fr(1, 4), 6, 1), -64 * L4, p)
    chk("U3", U(Fr(1, 64), 42, 5), -1024 * L4, p)
    chk("U4", U(Fr(-1, 8), 6, 1), -64 * (L8 - Fr(1, 2) * leg(2, p) * L4), p)
    m1 = leg(-1, p); m2 = leg(-2, p); l2 = leg(2, p)
    # partner points
    Sz = lambda z, A, B, lo, hi: sum((A * k + B) * a2[k] * Fr(z) ** k for k in range(lo, hi))
    chk("partner z=4 upper", Sz(4, 3, 1, h + 1, p), -2 * m1 * p ** 3 * E, p4)
    chk("partner z=4 full", Sz(4, 3, 1, 0, p), p, p4)
    chk("partner z=-8 full", Sz(-8, 3, 1, 0, p), m1 * p + p ** 3 * E, p4)
    chk("partner z=-8 upper", Sz(-8, 3, 1, h + 1, p), p ** 3 * (E - 4 * l2 * L8), p4)
    # Rows 1-4
    rows = {1: (4, 1, Fr(-1), m1 * p + 2 * p ** 3 * L4, 0),
            2: (6, 1, Fr(1, 4), m1 * p, -2 * p ** 3 * L4),
            3: (6, 1, Fr(-1, 8), m2 * p + Fr(1, 2) * l2 * p ** 3 * L4, p ** 3 * (L8 - Fr(1, 2) * l2 * L4)),
            4: (42, 5, Fr(1, 64), 5 * m1 * p, -2 * p ** 3 * L4)}
    for r, (A, B, z, lo, hi) in rows.items():
        Slo = Sz(z, A, B, 0, h + 1); Shi = Sz(z, A, B, h + 1, p)
        chk(f"Row{r} lower", Slo, lo, p4); chk(f"Row{r} upper", Shi, hi, p4)
    chk("Row3 full", Sz(Fr(-1, 8), 6, 1, 0, p), m2 * p + p ** 3 * L8, p4)
    # Row 4 exact formula and mod p^6
    x = Fr(p, 2)
    bx = lambda s: poch(x - s + 1, s) / poch(1, s)
    Aa = Fr(1)
    for j in range(1, p):
        Aa *= 1 - Fr(p, 2 * j)
    Slo4 = Sz(Fr(1, 64), 42, 5, 0, h + 1)
    if Slo4 != 4 * p * comb(p - 1, h) * Fr(1, 16 ** h) * sum(bx(s) ** 2 for s in range(p + 1)):
        fails.append(("Row4 exact (first form)", 0))
    Es = sum((bx(s) - bx(p - s)) ** 2 for s in range(1, h + 1))
    if Slo4 != (-1) ** h * p * Aa * ((2 - Aa) ** 2 + 4 + 4 * Es):
        fails.append(("Row4 exact (second form)", 0))
    Hp = sum(Fr(1, j) for j in range(1, p))
    chk("Row4 lower mod p^6", Slo4, m1 * (5 * p - Fr(3, 4) * p ** 2 * Hp), p ** 6)
    # Row 11 and Row 12 (s = 4)
    a4 = [Fr(comb(4 * k, 2 * k) * C(k) ** 2, 256 ** k) for k in range(p)]
    lo11 = sum((20 * k + 3) * a4[k] * Fr(-1, 4) ** k for k in range(h + 1))
    hi11 = sum((20 * k + 3) * a4[k] * Fr(-1, 4) ** k for k in range(h + 1, p))
    chk("Row11 lower", lo11, m1 * p * (4 - Fr(1, 2 ** (p - 1))), p4)
    chk("Row11 upper", hi11, -m1 * p * (1 - Fr(1, 2 ** (p - 1))) + 6 * p ** 3 * L4, p4)
    chk("Row11 full", lo11 + hi11, 3 * m1 * p + 6 * p ** 3 * L4, p4)
    lo12 = sum((8 * k + 1) * a4[k] * Fr(1, 9) ** k for k in range(h + 1))
    hi12 = sum((8 * k + 1) * a4[k] * Fr(1, 9) ** k for k in range(h + 1, p))
    c3 = leg(-3, p)
    chk("Row12 lower p^3", lo12, c3 * p, p ** 3); chk("Row12 upper p^3", hi12, 0, p ** 3)
    chk("Row12 lower p^4", lo12, c3 * p + Fr(1, 4) * p ** 3 * L3, p4)
    chk("Row12 upper p^4", hi12, -Fr(17, 8) * p ** 3 * L3, p4)
    # Row 12 (iii): 45 chi L == -4q2^2 + 12 q2 q3 + 4 Li2(-2) + 6 Y  (p >= 11)
    if p >= 11:
        Li = sum(Fr((-2) ** k, k * k) for k in range(1, p))
        Y = sum(Fr((-3) ** j, j * j) for j in range(1, h + 1))
        chk("Row12 (iii)", 45 * c3 * L3, -4 * q2 ** 2 + 12 * q2 * q3 + 4 * Li + 6 * Y, p)
    counts[p] = True

print(f"primes checked: {len(counts)} (5 <= p < {PMAX})")
print("failures:", len(fails))
for f in fails[:40]:
    print("  FAIL", f)
