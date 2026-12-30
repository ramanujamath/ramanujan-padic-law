#!/usr/bin/env python3
"""Wave 8, task 2 (novelty check for manuscript/journal/anomalous_series.tex).

Checks, in exact arithmetic modulo p^2, p^3 or p^4 as printed, the published or conjectured congruences that
notes/literature/anomalous_prior_results.md relates to the anomalous paper, at every admissible prime 19 <= p < 400.
Pure Python (no sympy / flint).

  [L5]   Sun, arXiv:1103.4325 (Adv. Lect. Math. 27 (2013)), Conjectures 6.4, 6.5: the L5 series at -1/828, -1/15228,
         sum (190k+29) C(2k,k) b_k/(-828)^k == 29 p (p/23)  and  sum (682k+71) C(2k,k) b_k/(-15228)^k == 71 p (p/47)
         (mod p^2), b_k the Apery numbers for zeta(2); also: (p/23) = chi_{-23}(p), (p/47) = chi_{-47}(p), and the
         same sums are NOT == A chi(p) p (mod p^3) (count of exceptions).
  [Domb] Sun, arXiv:1103.4325, Conjectures 5.2, 5.3 (Domb numbers G_k):
         sum (3k+2) G_k/(-2)^k == 2 p (-1/p) (mod p^3);  sum (3k+1) G_k/(-32)^k == p (-1/p) + p^3 E_{p-3} (mod p^4);
         sum (2k+1) G_k/(-8)^k == p (p/3) (mod p^3).
         With E_{p-3} == 2 L(3-p, chi_-4) (checked here too) the second one is the law of [Jha] with c = 2, the
         constant of notes/apery_like_survey.md; the full mod-p^4 laws of the survey at -1/2 (c = 12 for A = 2, i.e. 6 per unit
         of A as the survey normalizes), -1/8 (c = 15/4)
         are checked as well.
  [Apery] Sun, arXiv:0911.5665v59, Conjecture B17 (reported there as confirmed by Guo and Zeng):
         sum (2k+1)(-1)^k A_k == p (p/3) (mod p^3); and the survey's law mod p^4 with c = 3/2.
  [T]    Sun, arXiv:1103.4325, Conjecture 1.3: sum (105k+44)(-1)^k C(2k,k)^2 T_k == p(20 + 24 (p/3)(2 - 3^{p-1}))
         (mod p^3), T_k the central trinomial coefficients: a Fermat quotient in the p^2 term.
  [F4]   Cooper's Franel^4 series at -1/64 (4k+1) and -1/324 (17k+3) (listed in Sun, arXiv:2009.04379), not among the
         74 series of the paper: S_p == A chi(p) p (mod p^2) with chi = chi_{-15}, resp. chi_{-20}, and the number of
         primes at which S_p == A chi(p) p (mod p^3).

Usage: python3 -I scripts/anomalous_prior_check.py > data/anomalous/outside/anomalous_prior_check.txt
"""
from fractions import Fraction as Fr
from math import comb

PMIN, PMAX = 19, 400


def primes(a, b):
    return [n for n in range(a, b) if n > 1 and all(n % d for d in range(2, int(n ** 0.5) + 1))]


def jacobi(a, n):
    if n == 1:
        return 1
    a %= n
    res = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                res = -res
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            res = -res
        a %= n
    return res if n == 1 else 0


def kron_disc(D, a):  # Kronecker symbol (D/a), a > 0
    res = 1
    while a % 2 == 0:
        a //= 2
        if D % 2 == 0:
            return 0
        res *= 1 if D % 8 in (1, 7) else -1
    return res * jacobi(D, a)


def leg(a, p):
    return jacobi(a % p, p)


def bern_mod(p):
    B = [1]
    for m in range(1, p - 1):
        s = sum(comb(m + 1, j) * B[j] for j in range(m)) % p
        B.append((-s * pow(m + 1, -1, p)) % p)
    return B


def bpoly(n, x, B, p):
    xm = x.numerator * pow(x.denominator, -1, p) % p
    return sum(comb(n, j) * B[j] * pow(xm, n - j, p) for j in range(n + 1)) % p


def L3(D, p, B):
    """L(3-p, chi_D) mod p, D < 0 a fundamental discriminant, via -B_{n,chi}/n, n = p-2."""
    f, n = abs(D), p - 2
    s = sum(kron_disc(D, a) * bpoly(n, Fr(a, f), B, p) for a in range(1, f) if kron_disc(D, a))
    return (-pow(f, n - 1, p) * s * pow(n, -1, p)) % p


def euler_num(p, B):  # E_{p-3} mod p
    n = p - 3
    x = Fr(1, 2)
    v = (bpoly(n + 1, x, B, p) - pow(2, n + 1, p) * bpoly(n + 1, x / 2, B, p)) % p
    return 2 * v * pow(n + 1, -1, p) * pow(2, p - 3, p) % p


NMAX = PMAX
apery2 = [sum(comb(n, k) ** 2 * comb(n + k, k) for k in range(n + 1)) for n in range(NMAX)]       # zeta(2) numbers
domb = [sum(comb(n, k) ** 2 * comb(2 * k, k) * comb(2 * n - 2 * k, n - k) for k in range(n + 1)) for n in range(NMAX)]
apery3 = [sum(comb(n, k) ** 2 * comb(n + k, k) ** 2 for k in range(n + 1)) for n in range(NMAX)]
trin = [sum(comb(n, 2 * j) * comb(2 * j, j) for j in range(n // 2 + 1)) for n in range(NMAX)]  # central trinomial
franel4 = [sum(comb(n, k) ** 4 for k in range(n + 1)) for n in range(NMAX)]


def tsum(p, e, A, B, coef, z):
    """sum_{k<p} (A + B k) coef(k) z^k mod p^e, z a Fraction with p-unit denominator."""
    M = p ** e
    zz = z.numerator * pow(z.denominator, -1, M) % M
    s, zk = 0, 1
    for k in range(p):
        s = (s + (A + B * k) * coef(k) * zk) % M
        zk = zk * zz % M
    return s


def report(label, ok, tot, extra=""):
    print(f"{label}: {ok}/{tot} primes{(' ' + extra) if extra else ''}")


def main():
    P = primes(PMIN, PMAX)
    cbin = lambda k: comb(2 * k, k)
    res = {}

    def tally(key, cond):
        a, b = res.get(key, (0, 0))
        res[key] = (a + bool(cond), b + 1)

    for p in P:
        B = bern_mod(p)
        # [L5] Sun Conj 6.4, 6.5 (mod p^2) and the failure mod p^3
        for (den, A, Bc, q, D) in [(-828, 29, 190, 23, -23), (-15228, 71, 682, 47, -47)]:
            if den % p == 0 or q == p:
                continue
            f = lambda k: cbin(k) * apery2[k]
            s2 = tsum(p, 2, A, Bc, f, Fr(1, den))
            tally(f"[L5] Sun 1103.4325 Conj 6.{4 if q == 23 else 5}: sum({Bc}k+{A})C(2k,k)b_k/({den})^k == {A}p(p/{q}) mod p^2",
                  s2 == (A * p * leg(p, q)) % p ** 2)
            tally(f"[L5] (p/{q}) == chi_{D}(p)", leg(p, q) == kron_disc(D, p))
            s3 = tsum(p, 3, A, Bc, f, Fr(1, den))
            tally(f"[L5] z=1/{den}: S_p == A chi(p) p mod p^3 (anomaly: expected to FAIL)", s3 == (A * p * kron_disc(D, p)) % p ** 3)
        # [Domb]
        E = euler_num(p, B)
        L4 = L3(-4, p, B)
        Lm3 = L3(-3, p, B)
        tally("[Domb] E_{p-3} == 2 L(3-p,chi_-4) mod p", E == 2 * L4 % p)
        s = tsum(p, 3, 2, 3, lambda k: domb[k], Fr(-1, 2))
        tally("[Domb] Sun 1103.4325 Conj 5.2: sum(3k+2)G_k/(-2)^k == 2p(-1/p) mod p^3", s == 2 * p * leg(-1, p) % p ** 3)
        s4 = tsum(p, 4, 2, 3, lambda k: domb[k], Fr(-1, 2))
        tally("[Domb] survey law at -1/2 (c = 12 = 6A, the survey normalizes A = 1): == 2 chi_-4(p) p + 12 p^3 L(3-p,chi_-4) mod p^4", s4 == (2 * p * leg(-1, p) + 12 * p ** 3 * L4) % p ** 4)
        s4 = tsum(p, 4, 1, 3, lambda k: domb[k], Fr(-1, 32))
        tally("[Domb] Sun 1103.4325 Conj 5.2: sum(3k+1)G_k/(-32)^k == p(-1/p) + p^3 E_{p-3} mod p^4", s4 == (p * leg(-1, p) + p ** 3 * E) % p ** 4)
        tally("[Domb] same with c = 2: == chi_-4(p) p + 2 p^3 L(3-p,chi_-4) mod p^4", s4 == (p * leg(-1, p) + 2 * p ** 3 * L4) % p ** 4)
        s = tsum(p, 3, 1, 2, lambda k: domb[k], Fr(-1, 8))
        tally("[Domb] Sun 1103.4325 Conj 5.3: sum(2k+1)G_k/(-8)^k == p(p/3) mod p^3", s == p * leg(p, 3) % p ** 3)
        s4 = tsum(p, 4, 1, 2, lambda k: domb[k], Fr(-1, 8))
        tally("[Domb] survey law at -1/8: == chi_-3(p) p + (15/4) p^3 L(3-p,chi_-3) mod p^4",
              s4 == (p * leg(p, 3) + 15 * pow(4, -1, p ** 4) * p ** 3 * Lm3) % p ** 4)
        # [Apery]
        s = tsum(p, 3, 1, 2, lambda k: (-1) ** k * apery3[k], Fr(1))
        tally("[Apery] Sun 0911.5665 B17 (Guo-Zeng): sum(2k+1)(-1)^k A_k == p(p/3) mod p^3", s == p * leg(p, 3) % p ** 3)
        s4 = tsum(p, 4, 1, 2, lambda k: (-1) ** k * apery3[k], Fr(1))
        tally("[Apery] survey law: == chi_-3(p) p + (3/2) p^3 L(3-p,chi_-3) mod p^4",
              s4 == (p * leg(p, 3) + 3 * pow(2, -1, p ** 4) * p ** 3 * Lm3) % p ** 4)
        # [T] Sun Conj 1.3
        s = tsum(p, 3, 44, 105, lambda k: (-1) ** k * cbin(k) ** 2 * trin[k], Fr(1))
        tally("[T] Sun 1103.4325 Conj 1.3: sum(105k+44)(-1)^k C(2k,k)^2 T_k == p(20+24(p/3)(2-3^(p-1))) mod p^3",
              s == p * (20 + 24 * leg(p, 3) * (2 - pow(3, p - 1, p ** 3))) % p ** 3)
        # [F4] Cooper's Franel^4 series outside the 74
        for (den, A, Bc, D) in [(-64, 1, 4, -15), (-324, 3, 17, -20)]:
            if p in (2, 3, 5):
                continue
            s2 = tsum(p, 2, A, Bc, lambda k: franel4[k], Fr(1, den))
            tally(f"[F4] Franel^4 z=1/{den} ({Bc}k+{A}): S_p == A chi_{D}(p) p mod p^2", s2 == A * p * kron_disc(D, p) % p ** 2)
            s3 = tsum(p, 3, A, Bc, lambda k: franel4[k], Fr(1, den))
            tally(f"[F4] Franel^4 z=1/{den}: S_p == A chi_{D}(p) p mod p^3 (anomaly: expected to FAIL)", s3 == A * p * kron_disc(D, p) % p ** 3)
    print(f"Primes {PMIN} <= p < {PMAX}, admissible ones only; exact arithmetic.\n")
    for k, (a, b) in res.items():
        report(k, a, b)


if __name__ == "__main__":
    main()
