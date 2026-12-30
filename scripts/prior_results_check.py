#!/usr/bin/env python3
"""Numerical check of published (and conjectured) congruences for the 36 series of
manuscript/main.tex, tab:series, against the constants c of Theorem 1.1.

Pure Python, exact arithmetic mod p^4 (no sympy / flint needed).

For each row: S_p = sum_{k<p} (Ak+B) a_k z^k, S_lo = sum_{k<=(p-1)/2}, a_k = (1/2)_k(1/s)_k(1-1/s)_k/k!^3.
Checks, for admissible primes 19 <= p < 400 (p not dividing denominators of z and c, nor D):

  [thm]   S_p == B chi(p) p + c p^3 L(3-p,chi) mod p^4   for the rows with chi in {chi_-4, chi_-3, chi_-8}
          (L computed here); S_p == B chi(p) p mod p^3 for all 36 rows.
  [lit]   every literature statement listed in LIT below, exactly as published (mod p^4 or p^3),
          and, for the p^4 statements, the conversion of its constant to c:
            E_{p-3} == 2 L(3-p,chi_-4),  B_{p-2}(1/3) == 9 L(3-p,chi_-3),  E_{p-3}(1/4) == 16 L(3-p,chi_-8)  (mod p),
          each conversion also checked prime by prime.

Usage: python3 -I scripts/prior_results_check.py > data/anomalous/outside/prior_results_check.txt
"""
from fractions import Fraction as Fr
from math import comb

ROWS = {  # row: (s, A, B, z, D, c)   -- transcribed from manuscript/main.tex, tab:series
    1: (2, 4, 1, Fr(-1), -4, Fr(2)),
    2: (2, 6, 1, Fr(1, 4), -4, Fr(-2)),
    3: (2, 6, 1, Fr(-1, 8), -8, Fr(1)),
    4: (2, 42, 5, Fr(1, 64), -4, Fr(-2)),
    5: (3, 5, 1, Fr(-9, 16), -3, Fr(5, 2)),
    6: (3, 6, 1, Fr(1, 2), -3, Fr(-15, 4)),
    7: (3, 15, 2, Fr(2, 27), -4, Fr(-20, 9)),
    8: (3, 33, 4, Fr(4, 125), -3, Fr(-78, 25)),
    9: (3, 51, 7, Fr(-1, 16), -3, Fr(15, 2)),
    10: (3, 9, 1, Fr(-1, 80), -15, Fr(1, 4)),
    11: (4, 20, 3, Fr(-1, 4), -4, Fr(6)),
    12: (4, 8, 1, Fr(1, 9), -3, Fr(-15, 8)),
    13: (4, 28, 3, Fr(-1, 48), -3, Fr(15, 8)),
    14: (4, 10, 1, Fr(1, 81), -8, Fr(-1, 3)),
    15: (4, 7, 1, Fr(32, 81), -4, Fr(-10, 3)),
    16: (4, 65, 8, Fr(-256, 3969), -7, Fr(20, 3)),
    17: (4, 260, 23, Fr(-1, 324), -4, Fr(10, 3)),
    18: (4, 40, 3, Fr(1, 2401), -3, Fr(-45, 392)),
    19: (4, 280, 19, Fr(1, 9801), -11, Fr(-5, 24)),
    20: (4, 26390, 1103, Fr(1, 99**4), -8, Fr(-5, 1089)),
    21: (4, 21460, 1123, Fr(-1, 882**2), -4, Fr(50, 147)),
    22: (4, 644, 41, Fr(-1, 25920), -20, Fr(1, 6)),
    23: (3, 615, 53, Fr(-1, 1024), -3, Fr(15, 4)),
    24: (3, 165, 13, Fr(-1, 3024), -7, Fr(5, 18)),
    25: (3, 14151, 827, Fr(-1, 250000), -3, Fr(39, 50)),
    26: (6, 63, 8, Fr(-64, 125), -15, Fr(20)),
    27: (6, 28, 3, Fr(27, 125), -20, Fr(-15, 2)),
    28: (6, 154, 15, Fr(-27, 512), -8, Fr(15)),
    29: (6, 11, 1, Fr(4, 125), -15, Fr(-5, 8)),
    30: (6, 63, 5, Fr(8, 1331), -132, Fr(-5, 4)),
    31: (6, 342, 25, Fr(-1, 512), -24, Fr(5, 2)),
    32: (6, 506, 31, Fr(-9, 64000), -120, Fr(5, 12)),
    33: (6, 133, 8, Fr(64, 614125), -255, Fr(-5, 81)),
    34: (6, 5418, 263, Fr(-1, 512000), -15, Fr(5, 64)),
    35: (6, 261702, 10177, Fr(-1, 85184000), -1320, Fr(5, 104)),
    36: (6, 545140134, 13591409, Fr(-1728, 640320**3), -40020, Fr(5, 36992)),
}

# Literature statements.  kind: 'full' (k<p) or 'half' (k<=(p-1)/2); mod: 3 or 4.
# rhs: (unit coefficient as function of p, p^3 coefficient (kappa, X)) with X in
#   'E' = E_{p-3}, 'E2' = (2/p) E_{p-3}, 'B13' = B_{p-2}(1/3), 'E14' = E_{p-3}(1/4), None.
# unit: callable p -> integer coefficient of p.
def leg(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1

def kron(D, p):  # odd prime p
    return leg(D, p)

LIT = [
    # (label, row, kind, mod, unit(p), kappa, X, status)
    ("Sun IJM 56 (2012) Thm 1.1 [proved]", 1, 'full', 4, lambda p: leg(-1, p), Fr(1), 'E'),
    ("Sun IJM 56 (2012) Thm 1.1, half [proved]", 1, 'half', 4, lambda p: leg(-1, p), Fr(1), 'E'),
    ("Mao-Wen (arXiv:1910.00779) Thm 1.1 [proved]", 2, 'full', 4, lambda p: leg(-1, p), Fr(-1), 'E'),
    ("Long PJM 249 (2011) Thm 3 = (J.2), half [proved]", 2, 'half', 4, lambda p: leg(-1, p), Fr(0), None),
    ("Mao Acta Math Sin 40 (2024) Thm 1.1, half [proved]", 3, 'half', 4, lambda p: leg(-2, p), Fr(1, 4), 'E2'),
    ("Swisher RMS 2 (2015) (L.2), half [proved]", 3, 'half', 3, lambda p: leg(-2, p), Fr(0), None),
    ("Sun Sci China 54 (2011) Conj 5.1(ii); Hu-Mao RJ 42 (2017) [proved, not opened]", 4, 'full', 4, lambda p: 5 * leg(-1, p), Fr(-1), 'E'),
    ("Osburn-Zudilin JMAA 433 (2016) = (K.2), half [proved]", 4, 'half', 4, lambda p: 5 * leg(-1, p), Fr(0), None),
    ("Sun open conj (arXiv:0911.5665v59) Conj A8(ii) [conjecture]", 5, 'full', 4, lambda p: leg(-3, p), Fr(5, 18), 'B13'),
    ("Sun open conj A (6k+1)/6^{3k} [conjecture]", 6, 'full', 4, lambda p: leg(-3, p), Fr(-5, 12), 'B13'),
    ("Sun open conj A20(ii) [conjecture]", 9, 'full', 4, lambda p: 7 * leg(-3, p), Fr(5, 6), 'B13'),
    ("Mao-Wen (arXiv:1910.00779) Thm 1.2 [proved]", 11, 'full', 4, lambda p: 3 * leg(-1, p), Fr(3), 'E'),
    ("Zudilin JNT 129 (2009) Thm 3 [proved]", 11, 'full', 3, lambda p: 3 * leg(-1, p), Fr(0), None),
    ("Sun IJM 56 (2012) Thm 1.2, half (unit 1+3*2^(p-1)-4^(p-1)) [proved]", 11, 'half', 4, 'row11half', Fr(0), None),
    ("Guo-Zudilin Adv Math 346 (2019) (2) [proved]", 12, 'full', 3, lambda p: leg(-3, p), Fr(0), None),
    ("Guo-Zudilin Adv Math 346 (2019) (3), half [proved]", 12, 'half', 3, lambda p: leg(-3, p), Fr(0), None),
    ("Sun open conj A (8k+1)/48^{2k} [conjecture]", 12, 'full', 4, lambda p: leg(-3, p), Fr(-5, 24), 'B13'),
    ("Sun open conj A (28k+3) [conjecture]", 13, 'full', 4, lambda p: 3 * leg(-3, p), Fr(5, 24), 'B13'),
    ("Sun open conj A (10k+1)/12^{4k} [conjecture]", 14, 'full', 4, lambda p: leg(-2, p), Fr(-1, 48), 'E14'),
    ("Sun open conj A (7k+1)/648^k [conjecture]", 15, 'full', 4, lambda p: leg(-1, p), Fr(-5, 3), 'E'),
    ("Sun open conj A (260k+23) [conjecture]", 17, 'full', 4, lambda p: 23 * leg(-1, p), Fr(5, 3), 'E'),
    ("Sun open conj A (40k+3)/28^{4k} [conjecture]", 18, 'full', 4, lambda p: 3 * leg(-3, p), Fr(-5, 392), 'B13'),
    ("Sun open conj A (280k+19) [conjecture]", 19, 'full', 3, lambda p: 19 * leg(p, 11), Fr(0), None),
    ("Zudilin JNT 129 (2009) (23) [conjecture]", 20, 'full', 3, lambda p: 1103 * leg(-2, p), Fr(0), None),
    ("Zudilin JNT 129 (2009) (22) [conjecture]", 21, 'full', 3, lambda p: 1123 * leg(-1, p), Fr(0), None),
    ("Sun open conj A (644k+41) [conjecture]", 22, 'full', 3, lambda p: 41 * leg(-5, p), Fr(0), None),
    ("Sun open conj A (615k+53) [conjecture]", 23, 'full', 4, lambda p: 53 * leg(-3, p), Fr(5, 12), 'B13'),
    ("Sun open conj A (14151k+827) [conjecture]", 25, 'full', 4, lambda p: 827 * leg(-3, p), Fr(13, 150), 'B13'),
    ("Zudilin JNT 129 (2009) (24) [conjecture]", 25, 'full', 3, lambda p: 827 * leg(-3, p), Fr(0), None),
    ("Sun open conj A (154k+15)/(-2^15)^k [conjecture]", 28, 'full', 4, lambda p: 15 * leg(-2, p), Fr(15, 16), 'E14'),
    ("Sun open conj A9 (342k+25) [conjecture]", 31, 'full', 3, lambda p: 25 * leg(-6, p), Fr(0), None),
    ("Zudilin (21) / Sun A10 (5418k+263) [conjecture]", 34, 'full', 3, lambda p: 263 * leg(-15, p), Fr(0), None),
    ("Sun open conj A11 (261702k+10177) [conjecture]", 35, 'full', 3, lambda p: 10177 * leg(-330, p), Fr(0), None),
    ("Sun open conj A12 (Chudnovsky) [conjecture]", 36, 'full', 3, lambda p: 13591409 * leg(-10005, p), Fr(0), None),
]


def bern_mod(p):
    """B_0..B_{p-2} mod p (all p-integral)."""
    B = [1]
    for m in range(1, p - 1):
        s = sum(comb(m + 1, j) * B[j] for j in range(m)) % p
        B.append((-s * pow(m + 1, -1, p)) % p)
    return B


def bpoly(n, x, B, p):  # B_n(x) mod p, x = Fraction with p-unit denominator
    xm = x.numerator * pow(x.denominator, -1, p) % p
    return sum(comb(n, j) * B[j] * pow(xm, n - j, p) for j in range(n + 1)) % p


def L3(D, p, B):
    """L(3-p, chi_D) mod p for fundamental discriminant D < 0, via -B_{n,chi}/n, n = p-2."""
    f = abs(D)
    n = p - 2
    s = 0
    for a in range(1, f):
        ch = kron_disc(D, a)
        if ch:
            s += ch * bpoly(n, Fr(a, f), B, p)
    Bnchi = pow(f, n - 1, p) * s % p
    return (-Bnchi * pow(n, -1, p)) % p


def kron_disc(D, a):  # Kronecker symbol (D/a), a>0
    res = 1
    # factor 2
    while a % 2 == 0:
        a //= 2
        if D % 2 == 0:
            return 0
        res *= 1 if D % 8 in (1, 7) else -1
    # Jacobi (D/a) for odd a
    return res * jacobi(D, a)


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


def euler_num(p, B):  # E_{p-3} mod p via E_n = 2^n E_n(1/2), E_n(x) = 2/(n+1)(B_{n+1}(x) - 2^{n+1} B_{n+1}(x/2))
    return euler_poly(p, Fr(1, 2), B) * pow(2, p - 3, p) % p


def euler_poly(p, x, B):
    n = p - 3
    v = (bpoly(n + 1, x, B, p) - pow(2, n + 1, p) * bpoly(n + 1, x / 2, B, p)) % p
    return 2 * v * pow(n + 1, -1, p) % p


def sums(row, p):
    s, A, Bc, z, D, c = ROWS[row]
    M = p ** 4
    zm = z.numerator * pow(z.denominator, -1, M) % M
    inv2s2 = pow(2 * s * s, -1, M)
    a = 1
    zk = 1
    S = 0
    Slo = None
    h = (p - 1) // 2
    for k in range(p):
        S = (S + (A * k + Bc) * a * zk) % M
        if k == h:
            Slo = S
        a = a * (2 * k + 1) * (s * k + 1) * (s * k + s - 1) % M * inv2s2 % M * pow((k + 1) ** 3, -1, M) % M if k + 1 < p else a
        zk = zk * zm % M
    return S, Slo


def admissible(row, p):
    s, A, Bc, z, D, c = ROWS[row]
    return z.denominator % p != 0 and c.denominator % p != 0 and D % p != 0 and (2 * s) % p != 0


def main():
    primes = [p for p in range(19, 400) if all(p % q for q in range(2, int(p ** 0.5) + 1))]
    out = []
    out.append("prior_results_check.py: exact checks mod p^4, admissible primes 19 <= p < 400")
    conv = {'E': [0, 0], 'B13': [0, 0], 'E14': [0, 0]}
    thm4 = {r: [0, 0] for r in ROWS if ROWS[r][4] in (-4, -3, -8)}
    thm3 = {r: [0, 0] for r in ROWS}
    lit = {lab: [0, 0, []] for lab, *_ in LIT}
    for p in primes:
        B = bern_mod(p)
        Lv = {D: L3(D, p, B) for D in (-4, -3, -8)}
        X = {'E': euler_num(p, B), 'B13': bpoly(p - 2, Fr(1, 3), B, p), 'E14': euler_poly(p, Fr(1, 4), B)}
        X['E2'] = leg(2, p) * X['E'] % p
        # conversions
        for key, D, k in (('E', -4, 2), ('B13', -3, 9), ('E14', -8, 16)):
            conv[key][1] += 1
            if (X[key] - k * Lv[D]) % p == 0:
                conv[key][0] += 1
        cache = {}
        for r in ROWS:
            if not admissible(r, p):
                continue
            s, A, Bc, z, D, c = ROWS[r]
            S, Slo = sums(r, p)
            cache[r] = (S, Slo)
            chi = kron_disc(D, p)
            thm3[r][1] += 1
            if (S - Bc * chi * p) % p ** 3 == 0:
                thm3[r][0] += 1
            if r in thm4:
                M = p ** 4
                cm = c.numerator * pow(c.denominator, -1, M) % M
                thm4[r][1] += 1
                if (S - Bc * chi * p - cm * p ** 3 * Lv[D]) % M == 0:
                    thm4[r][0] += 1
        for lab, r, kind, mod, unit, kappa, Xk in LIT:
            if r not in cache:
                continue
            S, Slo = cache[r]
            val = S if kind == 'full' else Slo
            M = p ** mod
            if unit == 'row11half':
                x = pow(2, p - 1, M)
                u = leg(-1, p) * (1 + 3 * x - x * x)
            else:
                u = unit(p)
            rhs = u * p
            if Xk is not None and mod == 4:
                km = kappa.numerator * pow(kappa.denominator, -1, M) % M
                rhs += km * p ** 3 * X[Xk]
            lit[lab][1] += 1
            if (val - rhs) % M == 0:
                lit[lab][0] += 1
            else:
                lit[lab][2].append(p)
    out.append("")
    out.append("Constant conversions (mod p), all primes 19 <= p < 400:")
    for key, txt in (('E', 'E_{p-3} == 2 L(3-p,chi_-4)'), ('B13', 'B_{p-2}(1/3) == 9 L(3-p,chi_-3)'), ('E14', 'E_{p-3}(1/4) == 16 L(3-p,chi_-8)')):
        out.append(f"  {txt}: {conv[key][0]}/{conv[key][1]}")
    out.append("")
    out.append("Theorem 1.1 of main.tex, S_p == B chi p + c p^3 L(3-p,chi) mod p^4 (rows with chi_-4, chi_-3, chi_-8):")
    out.append("  " + ", ".join(f"R{r} {v[0]}/{v[1]}" for r, v in thm4.items()))
    out.append("Zudilin-type S_p == B chi p mod p^3, all 36 rows:")
    out.append("  " + ", ".join(f"R{r} {v[0]}/{v[1]}" for r, v in thm3.items()))
    out.append("")
    out.append("Literature statements, checked as published (row, sum, modulus): passes/primes [failing primes]")
    for lab, r, kind, mod, *_ in LIT:
        a, b, bad = lit[lab]
        out.append(f"  Row {r:2d} {kind:4s} mod p^{mod}: {a}/{b}  {lab}" + (f"  FAIL at {bad}" if bad else ""))
    out.append("")
    out.append("Constant match with c (p^4 statements): kappa * X == c * L(3-p,chi) mod p with the conversions above:")
    kfac = {'E': 2, 'B13': 9, 'E14': 16}
    for lab, r, kind, mod, unit, kappa, Xk in LIT:
        if mod == 4 and Xk in kfac and kind == 'full':
            c = ROWS[r][5]
            implied = kappa * kfac[Xk]
            out.append(f"  Row {r:2d}: published kappa = {kappa} on {Xk}  ->  c = {implied}; table c = {c}; {'MATCH' if implied == c else 'DIFFER'}")
    print("\n".join(out))


if __name__ == "__main__":
    main()
