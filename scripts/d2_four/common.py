"""Shared helpers for scripts/d2_four (d_2 for (10,3,9), 6A, L5, L9)."""
from fractions import Fraction as Fr
from math import comb

FAM = {'6A': (7, 2, -8), '1039': (10, 3, 9), 'L5': (11, 3, -1), 'L9': (9, 3, 27)}


def primes(lo, hi):
    return [q for q in range(max(lo, 2), hi) if all(q % r for r in range(2, int(q ** .5) + 1))]


def md(x, M):
    x = Fr(x)
    return x.numerator * pow(x.denominator, -1, M) % M


def fq(x, p, M):
    x = Fr(x)
    return ((md(Fr(x.numerator ** (p - 1), x.denominator ** (p - 1)), p ** 3) - 1) // p) % M


def Li2(t, p):
    t = md(t, p)
    return sum(pow(t, k, p) * pow(k * k, -1, p) for k in range(1, p)) % p


def Lm3(p):
    """L(3-p, chi_{-3}) mod p and chi_{-3}(p)."""
    chi = 1 if p % 3 == 1 else -1
    return md(sum(Fr(1, i * i) for i in range(1, p // 3 + 1)) * 2 * chi / 9, p), chi


def Bp3(p):
    """B_{p-3} mod p via H^{(2)}... use sum_{k<p/2}1/k^2? no: B_{p-3} == -(3/... ) use Glaisher: sum_{k=1}^{p-1} 1/k^3? """
    # H_{p-1} == -p^2 B_{p-3}/3 mod p^3
    M = p ** 3
    h = sum(pow(k, -1, M) for k in range(1, p)) % M
    assert h % (p * p) == 0
    return (-3 * (h // (p * p))) % p


def seqs(abc, N, M):
    """v_n, s_n (companion, s_0=0, s_1=1) of the C-family modulo M, n < N; also u~ = v/binom(2n,n)."""
    a, b, c = abc
    P = lambda n: 2 * (2 * n - 1) * (a * n * n - a * n + b)
    Q = lambda n: 4 * c * (n - 1) * (2 * n - 1) * (2 * n - 3)
    s = [0, 1]; v = [1, 2 * b]
    for n in range(2, N):
        d = pow(n ** 3, -1, M)
        s.append((P(n) * s[-1] - Q(n) * s[-2]) * d % M)
        v.append((P(n) * v[-1] - Q(n) * v[-2]) * d % M)
    return v, s


def exact_seqs(abc, N):
    a, b, c = abc
    u = [Fr(1), Fr(b)]; t = [Fr(0), Fr(1, 2)]
    for n in range(2, N):
        for y in (u, t):
            y.append(((a * n * n - a * n + b) * y[n - 1] - c * (n - 1) ** 2 * y[n - 2]) / (n * n))
    return u, t   # Zagier u_n and s~_n = s_n / binom(2n,n)
