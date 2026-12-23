"""Conjecture B for the five rational-W Leg32/Leg54 series through hat Y (sec/digits.tex, thm:legconjB, obs:legYhat).

For each series (A+Bn, z) and prime p (13 <= p < PMAX, prime to the data):
 * hat Y = g'(0) of lem:d2exact, computed from the exact identity T_1 + p hat Y == -binom(2p-2,p-1) S_varsigma/(4c p^2)
   (mod p^2), S_varsigma = sum_{n<p} (A+B(p+n)) varsigma_n(p) z^n (lem:natsplit), and T_1 = sum_{k<p}(A+Bk) s_k z^k;
 * the law hat Y == Q_z + ((4c_z/b + B)/4) chi L (mod p) with the Q_z of obs:legYhat;
 * the p^4 formula of thm:legconjB, with S_p computed directly modulo p^4.
Usage: python3 leg_conjB_yhat.py [PMAX]   (default 300)
"""
import sys
from fractions import Fraction as Fr
from math import comb

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 300


def primes(lo, hi):
    return [q for q in range(lo, hi) if q > 1 and all(q % r for r in range(2, int(q ** .5) + 1))]


def md(x, M):
    x = Fr(x)
    return x.numerator * pow(x.denominator, -1, M) % M


def fq(x, p, M):
    """Fermat quotient of the rational x, modulo M (M | p^2)."""
    x = Fr(x)
    return ((md(Fr(x.numerator ** (p - 1), x.denominator ** (p - 1)), p ** 3) - 1) // p) % M


def Li2(t, p):
    t = md(t, p)
    return sum(pow(t, k, p) * pow(k * k, -1, p) for k in range(1, p)) % p


def Lval(p, D):
    if D == -3:
        chi = 1 if p % 3 == 1 else -1
        return md(sum(Fr(1, i * i) for i in range(1, p // 3 + 1)) * 2 * chi / 9, p), chi
    chi = 1 if p % 4 == 1 else -1
    return md(sum(Fr(1, i * i) for i in range(1, p // 4 + 1)) * chi / 8, p), chi


L2 = lambda t: ('Li', t)
SER = [  # family, (a,b,c), r, D_u, z, A, B, c_z, W exponents, Q_z
    ('Leg32', (32, 12, 256), 16, -4, Fr(1, 576), 1, 8, Fr(-6), {3: Fr(-1, 2)},
     {L2(-2): Fr(-1, 4), L2(4): Fr(-1, 32), (3, 3): Fr(-9, 32)}),
    ('Leg54', (54, 21, 729), 27, -3, Fr(1, 300), 1, 32, Fr(-119), {2: Fr(6), 5: Fr(-12)},
     {L2(-2): Fr(-38, 27), L2(4): Fr(-46, 243), L2(5): Fr(100, 81), L2(-5): Fr(250, 243), (2, 2): Fr(124, 243),
      (2, 3): Fr(-250, 81), (2, 5): Fr(-200, 81), (3, 5): Fr(500, 81), (5, 5): Fr(-175, 243)}),
    ('Leg54', (54, 21, 729), 27, -3, Fr(-1, 1350), 13, 81, Fr(483, 8), {2: Fr(3), 5: Fr(3, 2)},
     {L2(-2): Fr(67, 36), L2(4): Fr(17, 72), L2(-5): Fr(25, 72), (2, 2): Fr(-2, 3), (2, 3): Fr(25, 6),
      (2, 5): Fr(-25, 36), (3, 5): Fr(25, 12), (5, 5): Fr(-25, 16)}),
    ('Leg54', (54, 21, 729), 27, -3, Fr(1, 8748), 17, 160, Fr(-147, 5), {2: Fr(-2, 5), 3: Fr(-4, 5)},
     {L2(-2): Fr(6, 5), (2, 2): Fr(-12, 5), (2, 3): Fr(-6, 5), (3, 3): Fr(-6, 5)}),
    ('Leg54', (54, 21, 729), 27, -3, Fr(1, 326700), 1427, 18144, Fr(-165), {2: Fr(30, 7), 5: Fr(12, 7), 11: Fr(-24, 7)},
     None),
]


def run(fam, abc, r, D, z, A, B, cz, W, Qz, p):
    a, b, c = abc
    K = 6; M = p ** K
    P = lambda n: 2 * (2 * n - 1) * (a * n * n - a * n + b)
    Q = lambda n: 4 * c * (n - 1) * (2 * n - 1) * (2 * n - 3)
    zz = md(z, M)
    s = [0, 1]; v = [1, 2 * b]
    for n in range(2, p):
        s.append((P(n) * s[-1] - Q(n) * s[-2]) * pow(n ** 3, -1, M) % M)
        v.append((P(n) * v[-1] - Q(n) * v[-2]) * pow(n ** 3, -1, M) % M)
    T1 = sum((A + B * k) * s[k] * pow(zz, k, M) for k in range(p)) % M
    Sp = sum((A + B * k) * v[k] * pow(zz, k, M) for k in range(p)) % p ** 4
    sg = [1, 0]
    for k in range(1, p):
        n = k + p
        sg.append((P(n) * sg[-1] - Q(n) * sg[-2]) * pow(n ** 3, -1, M) % M)
    Ss = sum((A + B * (p + n)) * sg[n + 1] * pow(zz, n, M) for n in range(p)) % M
    num = (-comb(2 * p - 2, p - 1) * Ss) % M
    assert num % (p * p) == 0
    TY = (num // (p * p)) * pow(4 * c, -1, p ** 3) % p ** 2
    d = (TY - T1) % p ** 2
    assert d % p == 0
    Yh = (d // p) % p
    L, chi = Lval(p, D)
    lawok = None
    if Qz is not None:
        val = 0
        for key, cf in Qz.items():
            f = Li2(key[1], p) if key[0] == 'Li' else fq(key[0], p, p) * fq(key[1], p, p)
            val += md(cf, p) * f
        lawok = Yh == (val + md((4 * cz / b + B) / 4, p) * chi * L) % p
    Xt = sum(md(e, p * p) * fq(l, p, p * p) for l, e in W.items()) % (p * p)
    Xl = (Xt - p * sum(md(e, p) * fq(l, p, p) ** 2 * pow(2, -1, p) for l, e in W.items())) % (p * p)
    Lc = md(cz - c * z * (4 * cz / b + B), p)
    pred = (chi * p * A + chi * p * p * Xl + p ** 3 * ((Lc * L + chi * ((2 * fq(r, p, p) + fq(z, p, p)) * (Xt % p) + md(4 * c * z, p) * Yh)) % p)) % p ** 4
    return lawok, Sp == pred, chi


out = []
for ser in SER:
    fam, abc, r, D, z, A, B, cz, W, Qz = ser
    lam = 4 * r
    res = []
    for p in primes(13, PMAX):
        if any(x % p == 0 for x in (z.numerator, z.denominator, (1 - lam * z).numerator, (1 - lam * z).denominator, A, B, cz.numerator, cz.denominator)):
            continue
        res.append(run(*ser, p))
    n = len(res)
    law = 'not fitted' if Qz is None else f'{sum(1 for x in res if x[0])}/{n}'
    out.append(f'{fam} at {z}: hat Y law {law}; p^4 formula of thm:legconjB {sum(1 for x in res if x[1])}/{n} '
               f'(split {sum(1 for x in res if x[1] and x[2] == 1)}/{sum(1 for x in res if x[2] == 1)}), 13<=p<{PMAX}')
print('\n'.join(out))
