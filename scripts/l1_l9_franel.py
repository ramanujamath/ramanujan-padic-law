"""Checks for (L1) for L9 (proved for all p) and for (17,6,72) (reduced to three Franel congruences),
notes/proof_sketch/anomalous_series_draft.tex, Theorem thm:L1L9 and Proposition prop:L1franel.

1. L9, u_n = sum_i C(n,3i) 3^(n-3i) (-1)^i (3i)!/i!^3:
   the explicit A_p, B_p of the proof (phi_{3s} = g_{3s}(H_{3s}-H_s), psi from one carry) agree with the
   coefficients extracted from u_{mp}, m = 2..5, 7 <= p < 45; and the congruences used in the proof
   (A_p == beta_p, B_p == 0, beta_p from u_p, Y == -sum t_s D_s / s) hold for 5 <= p < PMAX_L9.
2. (17,6,72), u_n = sum_k C(n,k) 8^(n-k) (-1)^k f_k (Franel f):
   A_p = 8 sum f_r H_r/(r 8^r) - 24 sum F'_r/(r 8^r),  B_p = 32 q^2 + 64 sum (3F'_r - f_r/r - q f_r)/(r 8^r),
   F'_r = sum_b C(r,b)^3 (H_r - H_b), agree with u_{mp}, m = 2..5, 7 <= p < 42;
   and the three congruences
     (I)   sum_{r<p} f_r/(r 8^r) == q - p q^2/2   (mod p^2),   q = (8^(p-1)-1)/p,
     (II)  sum_{r<p} F'_r/(r 8^r) == 0           (mod p),
     (III) sum_{r<p} f_r/(r^2 8^r) == -q^2/2     (mod p)
   hold for 5 <= p < PMAX_F (II: p < PMAX_F2).
Run:  python3 scripts/l1_l9_franel.py [PMAX_L9 [PMAX_F [PMAX_F2]]]
"""
import sys
from fractions import Fraction as Fr
from math import comb, factorial
from sympy import primerange

PL9 = int(sys.argv[1]) if len(sys.argv) > 1 else 200
PF = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
PF2 = int(sys.argv[3]) if len(sys.argv) > 3 else 1000


def H(n):
    return sum(Fr(1, i) for i in range(1, n + 1))


def md(x, p):
    x = Fr(x)
    return x.numerator * pow(x.denominator, -1, p) % p


# ---------------- 1. L9 ----------------
def uL9(n):
    return sum(comb(n, 3 * i) * 3 ** (n - 3 * i) * (-1) ** i * factorial(3 * i) // factorial(i) ** 3
               for i in range(n // 3 + 1))


def v(s):
    return Fr(factorial(3 * s), 27 ** s * factorial(s) ** 3)


def L9_AB(p):
    M = (p - 1) // 3
    L = p - 1 - M
    q = Fr(3 ** (p - 1) - 1, p)
    Y = sum((v(s) / p) / s for s in range(M + 1, L + 1))
    A = sum(v(s) * H(s) / s for s in range(1, M + 1))
    B = Fr(9, 2) * q * q + sum(v(s) / s * (3 * (H(3 * s) - H(s)) - Fr(1, s) - 3 * q) for s in range(1, M + 1)) + 3 * Y
    return A, B, Y, M, q


bad = 0
for p in primerange(7, 45):
    A, B, *_ = L9_AB(p)
    for m in range(2, 6):
        lhs = uL9(m * p) - uL9(m) - m * (uL9(p) - uL9(1)) * uL9(m - 1)
        assert lhs % p ** 2 == 0
        bad += md(Fr(lhs, p ** 2) - m * (m - 1) * (A * uL9(m - 1) + B * uL9(m - 2)), p) != 0
assert bad == 0
print('1a. L9: explicit A_p, B_p match u_{mp}, m<=5, 7<=p<45')
for p in primerange(5, PL9):
    A, B, Y, M, q = L9_AB(p)
    t = lambda s: (-1) ** s * comb(M, s) * comb(M + s, s)
    beta = -Fr(3, 2) * q * q + Y + sum(H(3 * s - 1) * t(s) / s for s in range(1, M + 1))
    assert md(A - beta, p) == 0 and md(B, p) == 0, p
    assert md(Fr(uL9(p) - uL9(1), p ** 2) - beta, p) == 0, p
    assert md(Y + sum(t(s) * (H(3 * s) - H(s)) / s for s in range(1, M + 1)), p) == 0, p
print('1b. L9: A_p == beta_p, B_p == 0, beta_p formula, Y identity: OK for 5 <= p <', PL9)


# ---------------- 2. (17,6,72) ----------------
def fr(k):
    return sum(comb(k, i) ** 3 for i in range(k + 1))


U = {}


def u17(n):
    if n not in U:
        U[n] = sum(comb(n, k) * 8 ** (n - k) * (-1) ** k * fr(k) for k in range(n + 1))
    return U[n]


bad = 0
for p in primerange(7, 42):
    q = Fr(8 ** (p - 1) - 1, p)
    Fp = lambda r: sum(comb(r, b) ** 3 * (H(r) - H(b)) for b in range(r + 1))
    A = 8 * sum(Fr(fr(r), 8 ** r) * H(r) / r for r in range(1, p)) - 24 * sum(Fr(1, 8 ** r) * Fp(r) / r for r in range(1, p))
    B = 32 * q * q + 64 * sum(Fr(1, 8 ** r) * (3 * Fp(r) - Fr(fr(r), r) - q * fr(r)) / r for r in range(1, p))
    for m in range(2, 6):
        lhs = u17(m * p) - u17(m) - m * (u17(p) - u17(1)) * u17(m - 1)
        assert lhs % p ** 2 == 0
        bad += md(Fr(lhs, p ** 2) - m * (m - 1) * (A * u17(m - 1) + B * u17(m - 2)), p) != 0
assert bad == 0
print('2a. (17,6,72): explicit A_p, B_p match u_{mp}, m<=5, 7<=p<42')

inv = lambda a, m: pow(a % m, -1, m)
for p in primerange(5, PF):
    m2 = p * p
    f = [1, 2]
    for n in range(1, p - 1):
        f.append(((7 * n * n + 7 * n + 2) * f[n] + 8 * n * n * f[n - 1]) * inv((n + 1) ** 2, m2) % m2)
    i8 = inv(8, m2)
    q = ((pow(8, p - 1, p ** 3) - 1) // p) % m2
    S1 = 0
    S3 = 0
    pw = 1
    for r in range(1, p):
        pw = pw * i8 % m2
        S1 += pw * f[r] * inv(r, m2)
        S3 += pw * f[r] * inv(r * r, p)
    assert (S1 - (q - p * q * q * inv(2, m2))) % m2 == 0, ('I', p)
    assert (S3 + q * q * inv(2, p)) % p == 0, ('III', p)
    if p < PF2:
        fac = [1] * p
        for i in range(1, p):
            fac[i] = fac[i - 1] * i % p
        ifac = [inv(x, p) for x in fac]
        Hr = [0] * p
        for r in range(1, p):
            Hr[r] = (Hr[r - 1] + inv(r, p)) % p
        S2 = 0
        i8p = inv(8, p)
        pw = 1
        for r in range(1, p):
            pw = pw * i8p % p
            Fpr = 0
            for b in range(r + 1):
                c = fac[r] * ifac[b] * ifac[r - b] % p
                Fpr += c * c * c * (Hr[r] - Hr[b])
            S2 += pw * (Fpr % p) * inv(r, p)
        assert S2 % p == 0, ('II', p)
print('2b. (17,6,72): (I), (III) OK for 5 <= p <', PF, '; (II) OK for 5 <= p <', PF2)
