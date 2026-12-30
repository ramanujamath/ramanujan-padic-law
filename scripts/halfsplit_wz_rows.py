"""WZ pairs cut at h = (p-1)/2 for Rows 5-36 (wave 5, task 2; lem:halfsplitWZ12, rem:halfsplitWZrows).

1. Inventory. The terminating-kernel scan scripts/wz_scan/wz5.c (kernels z^n x^k prod (b)_{s n + t k}^e with a factor
   1/(n-k)!, t in [-1,1] for s=1 and [-2,2] for s=2,3, k-only factors (b)_k^e, |e|<=2, at most two bases; F = P H with
   P = (B + A n) + k (c1 + c2 n + c3 k), G = Q/D H, Q cubic, D linear) was run on Rows 5-35 (Row 36 not run) in the
   representations (1/2)(1/s)(1-1/s)/(1)^3 and, for s=3,4, (1/2)(1)_{3n}/(1)^4 resp. (1/2)(1/2)_{2n}/(1)^3.
   Output: data/anomalous/outside/wz_scan/wz5_halfsplit_rows.txt. Non-trivial pairs: Row 11 (Zudilin's) and Row 12 (new).
2. Row 12 pair (found by the scan, solved exactly):
     F(n,k) = (4/3)^k 36^-n (8n - 2k + 1) (1/2)_{n-k} (1/2)_{2n+k} / ((n-k)! n!^2 (1/2)_k),
     G(n,k) = 18 (4/3)^k 36^-n (1/2)_{n-k} (1/2)_{2n+k-1} / ((n-1)!^2 (n-k)! (1/2)_k),
     F(n,k-1) - F(n,k) = G(n+1,k) - G(n,k)    [rational identity, checked symbolically]; F(n,0) = (8n+1) a_n 9^-n.
   Checks at every admissible prime 19 <= p < PMAX (and the identities at 5 <= p < PMAX):
     (a) exact: S_lo = F(h,h) + sum_{k=1}^h G(h+1,k);  F_12(h,h) = (16/27)^h F_11(h,h) / 3 exactly (F_11 of prop:halfsplitWZ),
         hence F_12(h,h) == (-1/p) p (16/27)^h (mod p^4);
     (b) v_p G(h+1,k) = 1 for 1 <= k <= h, but v_p of the sum is >= 2;
     (c) the sum is == chi_-3(p) p - (-1/p) p (16/27)^h (mod p^3)  [equivalent to Guo-Zudilin, prop:halfsplitGZ];
     (d) observed: the sum is == chi_-3(p) p + (1/4) p^3 L(3-p,chi_-3) - (-1/p) p (16/27)^h (mod p^4), equivalent to the
         fitted lower-half law S_lo == chi_-3(p) p + (1/4) p^3 L(3-p,chi_-3) (Table tab:halfsplit, c_hi = -17/8);
     (e) the single-sum form: sum_k G(h+1,k) = K' T, T = sum_{j=1}^h ((1/2)_j/j!) (3/4)^j (-p/2)_j/(-3p/2)_j,
         K' = 18 36^-(h+1) (4/3)^(h+1) (1/2)_p R / h!^2, R = (p+1/2)_{h+1}/(1/2)_{h+1}  (exact).
Round 2 (--T): the single sum T expanded in a = -p/2 (B1 mod p^2, B2 mod p), the closed form of B1, the proof of
   T/p mod p (hence P_2 = 0 for Row 12 from the pair alone), and the fitted laws of B1, B2 and of L(3-p,chi_-3).
Usage: python3 scripts/halfsplit_wz_rows.py [PMAX]          output: data/anomalous/outside/halfsplit_wz_rows.txt
       python3 scripts/halfsplit_wz_rows.py PMAX --T    output: data/anomalous/outside/halfsplit_wz_rows_T.txt"""
import sys, os
from fractions import Fraction as Fr
from math import factorial as fa
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from halfsplit_lit_check import halves, primes, jacobi, md, admissible
from halfsplit_wz_row11 import F11, vp
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def rf(a, m):
    r = Fr(1)
    for i in range(m): r *= a + i
    return r
H = Fr(1, 2)
def F12(n, k):
    if n < k or n < 0: return Fr(0)
    return Fr(4, 3) ** k * Fr(1, 36) ** n * (8 * n - 2 * k + 1) * rf(H, n - k) * rf(H, 2 * n + k) / (fa(n - k) * fa(n) ** 2 * rf(H, k))
def G12(n, k):
    if n < k or n < 1: return Fr(0)
    return 18 * Fr(4, 3) ** k * Fr(1, 36) ** n * rf(H, n - k) * rf(H, 2 * n + k - 1) / (fa(n - 1) ** 2 * fa(n - k) * rf(H, k))

def symbolic_check():
    import sympy as sp
    n, k = sp.symbols('n k'); h = sp.Rational(1, 2); x = sp.Rational(4, 3); z = sp.Rational(1, 36)
    r1 = (1 / x) * (n - k + h) * (k - h) / ((2 * n + k - h) * (n - k + 1))          # H(n,k-1)/H(n,k)
    r2 = z * (n - k + h) * (2 * n + k + h) * (2 * n + k + 3 * h) / ((n - k + 1) * (n + 1) ** 2)  # H(n+1,k)/H(n,k)
    P = lambda nn, kk: 8 * nn - 2 * kk + 1; Q = lambda nn, kk: 18 * nn ** 2; D = lambda nn, kk: 2 * nn + kk - h
    for nn in range(1, 6):          # ratios agree with the definitions
        for kk in range(1, nn + 1):
            Hn = F12(nn, kk) / P(nn, kk)
            assert F12(nn, kk - 1) / P(nn, kk - 1) / Hn == Fr(str(r1.subs({n: nn, k: kk})))
            assert F12(nn + 1, kk) / P(nn + 1, kk) / Hn == Fr(str(r2.subs({n: nn, k: kk})))
            assert G12(nn, kk) / Hn == Fr(str((Q(n, k) / D(n, k)).subs({n: nn, k: kk})))
    return sp.simplify(P(n, k - 1) * r1 - P(n, k) - r2 * Q(n + 1, k) / D(n + 1, k) + Q(n, k) / D(n, k)) == 0

def main():
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    import halfsplit_survey as hs
    out = []; P = out.append
    P(f"halfsplit_wz_rows.py PMAX={PMAX}")
    P(f"Row 12 pair: symbolic relation {symbolic_check()}; exact n,k<12: "
      f"{all(F12(n,k-1)-F12(n,k)==G12(n+1,k)-G12(n,k) for n in range(12) for k in range(1,12))}; "
      f"F(n,0) = (8n+1) a_n 9^-n: {all(F12(n,0)==(8*n+1)*rf(H,n)*rf(Fr(1,4),n)*rf(Fr(3,4),n)/fa(n)**3/9**n for n in range(12))}")
    ps = primes(5, PMAX); cnt = {x: 0 for x in 'abce'}; nd = 0; okd = 0
    for p in ps:
        h = (p - 1) // 2; M = p ** 4; c3 = jacobi(-3, p); c4 = jacobi(-1, p)
        Slo = sum(F12(n, 0) for n in range(h + 1)); Fhh = F12(h, h); Gs = [G12(h + 1, k) for k in range(1, h + 1)]; SG = sum(Gs)
        t = md(Fr(16, 27) ** h, M)
        cnt['a'] += Slo == Fhh + SG and Fhh == Fr(16, 27) ** h * F11(h, h) / 3 and (md(Fhh, M) - c4 * p * t) % M == 0
        cnt['b'] += all(vp(g, p) == 1 for g in Gs) and vp(SG, p) >= 2
        cnt['c'] += (md(SG, p ** 3) - (c3 * p - c4 * p * t)) % p ** 3 == 0
        R = rf(H + p, h + 1) / rf(H, h + 1); Kp = 18 * Fr(1, 36) ** (h + 1) * Fr(4, 3) ** (h + 1) * rf(H, p) * R / fa(h) ** 2
        T = sum(rf(H, j) / fa(j) * Fr(3, 4) ** j * rf(Fr(-p, 2), j) / rf(Fr(-3 * p, 2), j) for j in range(1, h + 1))
        cnt['e'] += SG == Kp * T
        if p >= 19 and admissible(12, p):
            nd += 1; L = hs.Lval(-3, p)
            okd += (md(SG, M) - (c3 * p + md(Fr(1, 4), p) * L * p ** 3 - c4 * p * t)) % M == 0
    n = len(ps)
    P(f"Row 12 at all primes 5 <= p < {PMAX} ({n}): (a) cut identity, F(h,h) = (16/27)^h F_11(h,h)/3, F(h,h) == (-1/p)p(16/27)^h mod p^4: {cnt['a']}/{n}; "
      f"(b) v_p G(h+1,k) = 1, v_p(sum) >= 2: {cnt['b']}/{n}; (c) sum == chi_-3 p - (-1/p)p(16/27)^h mod p^3: {cnt['c']}/{n}; (e) single-sum form exact: {cnt['e']}/{n}")
    P(f"Row 12 (d) observed, admissible 19 <= p < {PMAX}: sum == chi_-3 p + (1/4)p^3 L(3-p,chi_-3) - (-1/p)p(16/27)^h mod p^4: {okd}/{nd}")
    P("Scan summary: data/anomalous/outside/wz_scan/wz5_halfsplit_rows.txt")
    txt = "\n".join(out); print(txt)
    open(os.path.join(ROOT, 'data', 'anomalous', 'outside', 'halfsplit_wz_rows.txt'), 'w').write(txt + "\n")

if __name__ == '__main__' and not (len(sys.argv) > 2 and sys.argv[2] == '--T'):
    main()


# ---------------- round 2 of brief e_2: the single sum T (Row 12), rem:halfsplitWZrows(2)-(4), prop:halfsplitWZ12p2 ----------------
def T_pieces(p):
    """T, B1, B2, X(x) = sum_{i<=h} x^i/i, Y3 = sum_{j<=h} (-3)^j/j^2 (exact rationals)."""
    h = (p - 1) // 2; a = Fr(-p, 2); u = Fr(-3, 4)
    T = sum(rf(-h - a, j) * rf(a, j) / (rf(Fr(1), j) * rf(3 * a, j)) * Fr(3, 4) ** j for j in range(1, h + 1))
    Hs = [Fr(0)]; H2s = [Fr(0)]
    for i in range(1, h + 1): Hs.append(Hs[-1] + Fr(1, i)); H2s.append(H2s[-1] + Fr(1, i * i))
    from math import comb
    B1 = sum(comb(h, j) * u ** j * (Hs[h] - Hs[h - j] - 2 * Hs[j - 1]) for j in range(1, h + 1))
    B2 = sum(comb(h, j) * u ** j * (4 * H2s[j - 1] - Fr(1, 2) * (H2s[h] - H2s[h - j]) + Fr(1, 2) * (Hs[h] - Hs[h - j] - 2 * Hs[j - 1]) ** 2)
             for j in range(1, h + 1))
    X = lambda x: sum(Fr(x) ** i / i for i in range(1, h + 1))
    Y3 = sum(Fr((-3) ** j, j * j) for j in range(1, h + 1))
    return h, T, B1, B2, X, Y3, Hs[h]

def T_checks(PMAX):
    from fit_p3dilog import li2
    import halfsplit_survey as hs
    def q(l, p, k=1): return (pow(l, p - 1, p ** (k + 1)) - 1) // p % p ** k
    ps = primes(5, PMAX); c = {x: 0 for x in 'ABCDEF'}; nf = 0; okf = 0
    for p in ps:
        h, T, B1, B2, X, Y3, Hh = T_pieces(p); M3 = p ** 3
        c['A'] += (md(T, M3) - md(Fr(1, 3) * (Fr(1, 2 ** (p - 1)) - 1 - Fr(p, 2) * B1 + Fr(p * p, 4) * B2), M3)) % M3 == 0
        c4 = Fr(1, 4) ** h
        c['B'] += B1 == c4 * X(-3) - 2 * c4 * (Hh - X(4)) + 2 * X(Fr(1, 4)) - 2 * Hh
        c['C'] += (md(X(-3), p) + 2 * q(2, p)) % p == 0 and (md(X(4), p) + 3 * q(3, p)) % p == 0 and \
                  (md(X(Fr(1, 4)), p) - md(2 * q(2, p) - Fr(3, 2) * q(3, p), p)) % p == 0 and (md(B1, p) - (10 * q(2, p) - 9 * q(3, p))) % p == 0
        R = rf(H + p, h + 1) / rf(H, h + 1); Kp = 18 * Fr(1, 36) ** (h + 1) * Fr(4, 3) ** (h + 1) * rf(H, p) * R / fa(h) ** 2
        c['D'] += (md(Kp / p, p) - jacobi(-3, p)) % p == 0 and (md(T / p, p) - md(-2 * q(2, p) + Fr(3, 2) * q(3, p), p)) % p == 0
        if p >= 19 and admissible(12, p):
            nf += 1; q2, q3 = q(2, p), q(3, p); L2, L3, y3 = li2(-2, p), li2(-3, p), md(Y3, p); chiL = jacobi(-3, p) * hs.Lval(-3, p) % p
            b1d = ((md(B1, p * p) - (10 * q(2, p, 2) - 9 * q(3, p, 2))) % (p * p)) // p
            e1 = (b1d - md(Fr(-6 * q2 * q2 - 12 * q2 * q3 + 12 * q3 * q3 - 8 * L2 - 2 * L3 - y3, 2), p)) % p == 0
            e2 = (md(B2, p) - md(Fr(46 * q2 * q2 + 12 * q2 * q3 + 36 * q3 * q3 + 44 * L2 + 21 * L3 - 3 * y3, 5), p)) % p == 0
            e3 = (chiL - md(Fr(4 * q2 * q2 - 12 * q2 * q3 + 3 * q3 * q3 - 4 * L2 - 2 * L3 + 2 * y3, 15), p)) % p == 0
            okf += e1 and e2 and e3
    n = len(ps)
    return (f"T (Row 12) at all primes 5 <= p < {PMAX} ({n}): (A) T == (1/3)(2^(1-p) - 1 - (p/2)B1 + (p^2/4)B2) mod p^3: {c['A']}/{n}; "
            f"(B) closed form of B1 (exact): {c['B']}/{n}; (C) X(-3) == -2q2, X(4) == -3q3, X(1/4) == 2q2 - 3q3/2, B1 == 10q2 - 9q3 mod p: {c['C']}/{n}; "
            f"(D) K'/p == chi_-3(p), T/p == -2q2 + 3q3/2 mod p: {c['D']}/{n}\n"
            f"T fitted laws at admissible 19 <= p < {PMAX}: B1 second digit, B2 mod p, chi_-3 L(3-p,chi_-3) in the dilogarithm basis: {okf}/{nf}")

if __name__ == '__main__' and len(sys.argv) > 2 and sys.argv[2] == '--T':
    txt = T_checks(int(sys.argv[1])); print(txt)
    open(os.path.join(ROOT, 'data', 'anomalous', 'outside', 'halfsplit_wz_rows_T.txt'), 'w').write(txt + "\n")
