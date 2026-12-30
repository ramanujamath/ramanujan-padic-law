"""Checks for prop:halfsplitS2 (the four truncated upside-down congruences for s = 2, Rows 1-4 of Jha's table).

Notation (sec/digits.tex, lem:halftop, lem:s2refl, prop:halfsplitS2):
  h = (p-1)/2,  a_k = binom(2k,k)^3 / 64^k,  S_p(z;A,B) = sum_{k<p} (A k + B) a_k z^k = S_lo + S_hi (split at h),
  U_p(z;A,B) = sum_{j=1}^{h} (A j - B) (64/z)^j / (j^3 binom(2j,j)^3)   (truncated upside-down series),
  lem:halftop(c), s = 2:  S_hi == (z/8) p^3 U_p(z;A,B)  (mod p^4).

What is checked, in exact arithmetic, at every prime 5 <= p < PMAX (default 400; the brief asks for 19 <= p < 400):
 (R1) binom(2j,j) == (-4)^j binom(h,j) (mod p), 1 <= j <= h.
 (R2) lem:s2refl, termwise: the j-th term of U_p(z;A,B) at j -> h+1-j equals (-1/z)^{h+1} times the
      j-th term of U_p(1/z; -A, B - A/2)  (mod p), for the four rows and for random (z, A, B).
 (R3) the summed form U_p(z;A,B) == (-1/z)^{h+1} U_p(1/z; -A, B-A/2) (mod p), and its p^4 form
      S_hi(z;A,B) == -(-z/p) z S_hi(1/z; -A, B-A/2) (mod p^4), computed from the terms k > h directly.
 (H)  lem:halftop(c) for the four rows: S_hi == (z/8) p^3 U_p (mod p^4).
 (L)  the literature inputs: Long (van Hamme (J.2)): S_lo(1/4;6,1) == (-1/p) p (mod p^4);
      Mao: S_lo(-1/8;6,1) == (-2/p) p + (p^3/4)(2/p) E_{p-3} (mod p^4);
      Sun (Illinois J. Math. 2012): S_lo(-1;4,1) == S_p(-1;4,1) == (-1/p) p + p^3 E_{p-3} (mod p^4);
      Sun (Internat. J. Math. 2015, Thm 1.4): sum_{k=1}^{h} (21k-8)/(k^3 binom(2k,k)^3) == (-1)^{(p+1)/2} 4 E_{p-3} (mod p).
 (J)  Jha's full-sum laws for Rows 1-4: S_p == B chi(p) p + c p^3 L(3-p,chi) (mod p^4).
 (U)  the four congruences (U1)-(U4) and L(3-p,chi_{-4}) == E_{p-3}/2 (mod p).
 (C)  the consequences: Row 4 lower half S_lo(1/64;42,5) == 5(-1/p) p (mod p^4); and the three dual sums
      X = sum (3k-1)16^k/(k^3 C^3) == -4(-1/p) E_{p-3},  W = sum (3k-1)(-8)^k/(k^3 C^3) == 4(2/p) L(3-p,chi_{-8}) - E_{p-3}
      (mod p); Row 1: S_hi(-1;4,1) == 0 (mod p^4).
Usage: python3 scripts/halfsplit_s2_proof.py [PMAX]     output: data/anomalous/outside/halfsplit_s2_proof.txt
"""
import sys, os, random
from fractions import Fraction as F
from math import comb
from sympy import primerange, euler
from sympy import kronecker_symbol as kr

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
# Rows 1-4 of Jha's table: (A, B, z, D, c)
ROWS = {1: (4, 1, F(-1), -4, F(2)), 2: (6, 1, F(1, 4), -4, F(-2)),
        3: (6, 1, F(-1, 8), -8, F(1)), 4: (42, 5, F(1, 64), -4, F(-2))}


def md(x, M):
    """Fraction (p-integral) -> residue mod M."""
    x = F(x)
    return x.numerator * pow(x.denominator, -1, M) % M


def lval(D, p):
    """L(3-p, chi_D) mod p, via B_{m,chi} == (1/(f p)) sum_{n <= f p} chi(n) n^m (mod p), m = p-2."""
    f, m, M = abs(D), p - 2, p * p
    S = 0
    for n in range(1, f * p + 1):
        c = kr(D, n)
        if c:
            S = (S + c * pow(n, m, M)) % M
    assert S % p == 0
    B = (S // p) * pow(f, -1, p) % p
    return (-B * pow(m, -1, p)) % p


def halves(p, z, A, B, M):
    """(S_lo, S_hi) mod M for S_p(z;A,B)."""
    h = (p - 1) // 2
    zz, i64 = md(z, M), pow(64, -1, M)
    lo = hi = 0
    for k in range(p):
        t = (A * k + B) * pow(comb(2 * k, k), 3, M) * pow(i64 * zz % M, k, M) % M
        if k <= h:
            lo = (lo + t) % M
        else:
            hi = (hi + t) % M
    return lo, hi


def uterm(p, j, z, A, B):
    """j-th term of U_p(z;A,B) mod p."""
    return md(F(A * j) - B, p) * pow(md(F(64) / z, p), j, p) * pow(j ** 3 * pow(comb(2 * j, j), 3, p), -1, p) % p


def U(p, z, A, B):
    return sum(uterm(p, j, z, A, B) for j in range(1, (p - 1) // 2 + 1)) % p


def main():
    out, bad = [], 0
    out.append(__doc__.strip().splitlines()[0])
    out.append(f"primes 5 <= p < {PMAX}")
    rng = random.Random(2026)
    npr = 0
    for p in primerange(5, PMAX):
        npr += 1
        h, M = (p - 1) // 2, p ** 4
        E = int(euler(p - 3)) % p
        L4, L8 = lval(-4, p), lval(-8, p)
        L = {-4: L4, -8: L8}
        leg = lambda a: kr(a, p)
        fails = []
        # (R1)
        if any((comb(2 * j, j) - (-4) ** j * comb(h, j)) % p for j in range(1, h + 1)):
            fails.append('R1')
        # (R2), (R3)
        tests = [(z, A, B) for (A, B, z, D, c) in ROWS.values()]
        for _ in range(3):
            tests.append((F(rng.choice([-1, 1]) * rng.randint(1, 50), rng.randint(1, 50)), rng.randint(-20, 20), F(rng.randint(-20, 20), rng.choice([1, 2, 4]))))
        for (z, A, B) in tests:
            if z.numerator % p == 0 or z.denominator % p == 0 or F(B).denominator % p == 0:
                continue
            cst = pow(md(-1 / z, p), h + 1, p)
            for j in range(1, h + 1):
                if (uterm(p, h + 1 - j, z, A, B) - cst * uterm(p, j, 1 / z, -A, F(B) - F(A, 2))) % p:
                    fails.append('R2')
                    break
            if (U(p, z, A, B) - cst * U(p, 1 / z, -A, F(B) - F(A, 2))) % p:
                fails.append('R3U')
            # p^4 form needs integral weights: scale by 2
            A2, B2 = 2 * A, 2 * F(B)
            if B2.denominator == 1:
                hiz = halves(p, z, A2, int(B2), M)[1]
                hiw = halves(p, 1 / z, -A2, int(B2 - A), M)[1]
                if (hiz + leg(md(-z, p)) * md(z, M) * hiw) % M:
                    fails.append('R3p4')
        # rows
        res = {}
        for r, (A, B, z, D, c) in ROWS.items():
            lo, hi = halves(p, z, A, B, M)
            u = U(p, z, A, B)
            res[r] = (lo, hi, u)
            # (H)
            if (hi - md(z / 8, M) * p ** 3 * u) % M:
                fails.append(f'H{r}')
            # (J)
            Lp = L[D]
            if (lo + hi - B * leg(D) * p - md(c, M) * p ** 3 * Lp) % M:
                fails.append(f'J{r}')
        # (U) and L4 == E/2
        if (L4 - E * pow(2, -1, p)) % p:
            fails.append('L4E')
        tgt = {1: 0, 2: -64 * L4, 4: -1024 * L4, 3: -64 * (L8 - md(F(1, 2), p) * leg(2) * L4)}
        for r in ROWS:
            if (res[r][2] - tgt[r]) % p:
                fails.append(f'U{r}')
        # (L) literature inputs
        if (res[2][0] - leg(-1) * p) % M:
            fails.append('Long')
        if (res[3][0] - leg(-2) * p - md(F(1, 4), M) * leg(2) * E * p ** 3) % M:
            fails.append('Mao')
        if (res[1][0] - leg(-1) * p - E * p ** 3) % M or res[1][1] % M:
            fails.append('Sun12')
        Y = sum((21 * k - 8) * pow(k ** 3 * comb(2 * k, k) ** 3, -1, p) for k in range(1, h + 1)) % p
        if (Y - (-1) ** ((p + 1) // 2) * 4 * E) % p:
            fails.append('Sun15')
        # (C)
        if (res[4][0] - 5 * leg(-1) * p) % M:
            fails.append('C4lo')
        X = sum((3 * k - 1) * pow(16, k, p) * pow(k ** 3 * comb(2 * k, k) ** 3, -1, p) for k in range(1, h + 1)) % p
        W = sum((3 * k - 1) * pow(-8, k, p) * pow(k ** 3 * comb(2 * k, k) ** 3, -1, p) for k in range(1, h + 1)) % p
        if (X + 4 * leg(-1) * E) % p:
            fails.append('CX')
        if (W - 4 * leg(2) * L8 + E) % p:
            fails.append('CW')
        if fails:
            bad += 1
        out.append(f"p={p}: " + ("all checks pass" if not fails else "FAIL " + ",".join(fails)))
    out.append(f"summary: {npr - bad}/{npr} primes pass every check")
    path = os.path.join(ROOT, 'data', 'anomalous', 'outside', 'halfsplit_s2_proof.txt')
    with open(path, 'w') as fh:
        fh.write("\n".join(out) + "\n")
    print("\n".join(out[-5:]))


if __name__ == '__main__':
    main()
