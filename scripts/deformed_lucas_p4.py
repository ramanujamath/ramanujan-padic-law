"""The deformed Lucas congruence modulo p^4 (Proposition prop:L1vp4).

Notation as in lem:defjac: Gamma_c(n) = prod_{i<=n}(i+cv); S(N,x) = sum_{b<N}(b+x)(b+x+1);
B = B_{p-3}. Exact arithmetic modulo v^3. Checks:
 (a) L5: rho_n(v) = (9 T^(1/3)_n(v) - 4 T^(0)_n(v))/5 mod v^3, n <= NMAX, where
     T^(lam)_n = sum_k Gamma_1(n)Gamma_{1+lam}(n+k) / (Gamma_lam(k)^3 Gamma_{1-lam}(n-k)^2);
     and T^(lam) - rho = v^2 (lam(3lam-1) s~ + (1-lam)^2 g) with g independent of lam (lam = 0,1/3,1/2,1,2,-1);
 (b) deformed Jacobsthal mod p^4: beta_{mp}(pv) = beta_m(v) (1 - p^3 B/3 (S(2m,2v) - 2S(m,v)));
 (c) the formulas for rho_{mp}(pv) mod p^4 for 6A, (10,3,9), L5, 1 <= m <= MMAX;
 (d) A_m = r_{mp}(pv) = beta_{mp}(pv) rho_{mp}(pv) from (b), (c), against the recurrence.
Usage: python3 scripts/deformed_lucas_p4.py [MMAX] [PMAX]
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from deformed_lucas_binomial import rho, zag, mul, inv, gam, sub_pv
from fractions import Fraction as Fr
from math import factorial, comb
from sympy import bernoulli, primerange
import h1_frobenius as H

def md(x, M): x = Fr(x); return x.numerator * pow(x.denominator, -1, M) % M
def V(c0, c1=0): return [Fr(c0), Fr(c1), Fr(0)]
def add(*xs): return [sum(x[i] for x in xs) for i in range(3)]
def sc(a, x): return [a * y for y in x]
def S(N, x):
    cub = lambda y: mul(mul([y[0] - 1, y[1], y[2]], y), [y[0] + 1, y[1], y[2]])
    A = cub([x[0] + N, x[1], x[2]]); B = cub(x); return [(A[i] - B[i]) / 3 for i in range(3)]
def Hn(n, e=1): return sum(Fr(1, t**e) for t in range(1, n + 1))

# summands
def t1039(n, k):
    g = gam(k, 1)
    return sc(Fr(1, factorial(n - k)**2), mul(mul(mul(gam(n, 1), gam(n, 1)), gam(2 * k, 2)), inv(mul(mul(g, g), mul(g, g)))))
def c6(n, k, lam):
    c = mul(gam(n, 1), inv(mul(gam(k, lam), gam(n - k, 1 - lam)))); return mul(mul(c, c), c)
def tL5(n, k, lam):
    g = gam(k, lam); h = gam(n - k, 1 - lam)
    return mul(mul(gam(n, 1), gam(n + k, 1 + lam)), inv(mul(mul(mul(g, g), g), mul(h, h))))
def ssum(f, n): return add(*[f(n, k) for k in range(n + 1)])

def formula(fam, m, p):
    """rho_{mp}(pv) mod p^4 by Proposition prop:L1vp4."""
    B = Fr(bernoulli(p - 3)); q = p**3 * B
    if fam == '1039':
        K0 = sum(Fr(comb(2 * s, s), s * s) for s in range(1, p))
        K1 = p * sum(Fr(comb(2 * s, s), s * s) * (Hn(2 * s) - 2 * Hn(s)) for s in range(1, p))
        K2 = p * sum(Fr(comb(2 * s, s), s * s) * Hn(s - 1) for s in range(1, p))
        out = ssum(t1039, m)
        for j in range(m + 1):
            lam = add(sc(2, S(m, V(0, 1))), S(2 * j, V(0, 2)), sc(-4, S(j, V(0, 1))), sc(-2, S(m - j, V(0))))
            out = add(out, sc(-q / 3, mul(t1039(m, j), lam)))
        mv2 = mul(V(m, 1), V(m, 1))
        for j in range(m):
            out = add(out, sc(p * p, mul(mul(mv2, t1039(m - 1, j)), V(K0 + 2 * j * K1 - 2 * (m - j) * K2, 2 * K1))))
        return out
    if fam == '6A':
        mv3 = mul(mul(V(m, 1), V(m, 1)), V(m, 1)); out = [Fr(0)] * 3
        for lam, w in ((Fr(1, 2), Fr(4, 3)), (Fr(0), Fr(-1, 3))):
            acc = add(ssum(lambda n, k: c6(n, k, lam), m), sc(q / 2, mul(mv3, ssum(lambda n, k: c6(n, k, lam), m - 1))))
            for j in range(m + 1):
                mu = add(S(m, V(0, 1)), sc(-1, S(j, V(0, lam))), sc(-1, S(m - j, V(0, 1 - lam))))
                acc = add(acc, sc(-q, mul(c6(m, j, lam), mu)))
            out = add(out, sc(w, acc))
        return out
    if fam == 'L5':
        out = [Fr(0)] * 3
        for lam, w in ((Fr(1, 3), Fr(9, 5)), (Fr(0), Fr(-4, 5))):
            acc = ssum(lambda n, k: tL5(n, k, lam), m)
            for j in range(m + 1):
                nu = add(S(m, V(0, 1)), S(m + j, V(0, 1 + lam)), sc(-3, S(j, V(0, lam))), sc(-2, S(m - j, V(0, 1 - lam))))
                acc = add(acc, sc(-q / 3, mul(tL5(m, j, lam), nu)))
            for j in range(m):
                acc = add(acc, sc(q, mul(mul(mul(V(Fr(2, 3) - m, -1), V(m, 1)), V(m + j, 1 + lam)), tL5(m - 1, j, lam))))
            out = add(out, sc(w, acc))
        return out

FAMS = {'6A': (7, 2, -8), '1039': (10, 3, 9), 'L5': (11, 3, -1)}
def beta(n): return mul(gam(2 * n, 2), inv(mul(gam(n, 1), gam(n, 1))))

def main():
    MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    PMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 24
    # (a)
    r = rho(11, 3, -1, 30); st = zag(11, 3, -1, 30, (0, 1))
    T = lambda n, lam: ssum(lambda a, k: tL5(a, k, lam), n)
    okA = all(add(sc(Fr(9, 5), T(n, Fr(1, 3))), sc(Fr(-4, 5), T(n, Fr(0)))) == r[n] for n in range(31))
    g = [T(n, Fr(0))[2] - r[n][2] for n in range(13)]
    okL = all(T(n, lam)[:2] == r[n][:2] and T(n, lam)[2] - r[n][2] == lam * (3 * lam - 1) * st[n] + (1 - lam)**2 * g[n]
              for lam in (Fr(0), Fr(1, 3), Fr(1, 2), Fr(1), Fr(2), Fr(-1)) for n in range(13))
    print('(a) L5 interpolation n<=30:', okA, '; lambda-structure n<=12:', okL)
    tot = bad = 0
    for p in primerange(5, PMAX + 1):
        B = Fr(bernoulli(p - 3)); P4 = p**4
        for m in range(1, MMAX + 1):
            lhs = sub_pv(beta(m * p), p)
            rhs = mul(beta(m), add(V(1), sc(-p**3 * B / 3, add(S(2 * m, V(0, 2)), sc(-2, S(m, V(0, 1)))))))
            tot += 3; bad += sum(md(lhs[i] - rhs[i], P4) != 0 for i in range(3))
        for fam, (a, b, c) in FAMS.items():
            if c % p == 0: continue
            rr = rho(a, b, c, MMAX * p); R = H.r_coeffs(a, b, c, MMAX * p + 1, 3, scale=p)
            for m in range(1, MMAX + 1):
                f = formula(fam, m, p); lhs = sub_pv(rr[m * p], p)
                tot += 3; bad += sum(md(lhs[i] - f[i], P4) != 0 for i in range(3))
                Bm = add(V(1), sc(-p**3 * Fr(bernoulli(p - 3)) / 3, add(S(2 * m, V(0, 2)), sc(-2, S(m, V(0, 1))))))
                A = mul(mul(beta(m), Bm), f)
                tot += 3; bad += sum(md(R[m * p][i] - A[i], P4) != 0 for i in range(3))
    print('(b)-(d) checks', tot, 'failures', bad, '(5 <= p <=', PMAX, ', m <=', MMAX, ')')

if __name__ == '__main__':
    main()
