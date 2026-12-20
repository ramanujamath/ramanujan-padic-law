"""Round 7 of the four-large-series thread: checks for thm:legalpha (alpha_p = (v_p - v_1)/p^2 for Leg32, Leg54).
(1) the identities (a)-(d) of the proof exactly for n <= 60;
(2) the three groups of u_p/r^p mod p^3 (k = 0, p;  1 <= k <= m;  m < k < p) against their closed forms;
(3) alpha_p == 2r[(e'+e^2)(t-2P^2) + (2e^3+e^2-2e')S + e'(1+e)S_h + e^2 X] and the evaluations used;
(4) alpha_p == 256 chi_-4(p) L(3-p,chi_-4), resp. 729 chi_-3(p) L(3-p,chi_-3).
(5) thm:alpha1039: for (10,3,9), alpha_p == 2 sum_{k<p} binom(2k,k)/k^2 == 9 chi_-3(p) L(3-p,chi_-3) (u_n = sum binom(n,k)^2 binom(2k,k)).
Usage: python3 scripts/round7_legalpha.py PMAX"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from fractions import Fraction as Fr
from math import comb, factorial
from conjB_eis_series import Lval
def md(x, M): x = Fr(x); return x.numerator * pow(x.denominator, -1, M) % M
def poch(a, k):
    r = Fr(1)
    for i in range(k): r *= a + i
    return r
H = lambda n: sum(Fr(1, i) for i in range(1, n + 1))
H2 = lambda n: sum(Fr(1, i * i) for i in range(1, n + 1))
def identities(N=60):
    ok = True
    for n in range(1, N + 1):
        ok &= sum(Fr((-1)**k * comb(n, k), k) for k in range(1, n + 1)) == -H(n)
        ok &= sum(Fr((-1)**k * comb(n, k), k) * H(k - 1) for k in range(1, n + 1)) == (H(n)**2 - H2(n)) / 2
        ok &= sum(Fr((-1)**k * comb(n, k), k) * H(n - k) for k in range(1, n + 1)) == -H(n)**2 + H2(n) - H2(n // 2)
        ok &= sum(Fr((-1)**t, t * t * comb(n, t)) for t in range(1, n + 1)) == sum(Fr(1 + 2 * (-1)**j, j * j) for j in range(1, n + 1))
        ok &= sum((-1)**k * comb(n, k) * H(k) for k in range(n + 1)) == Fr(-1, n)
    return ok
def u(fam, n):
    if fam == 32: return sum(comb(n, k) * (-1)**k * comb(2*k, k)**2 * 16**(n - k) for k in range(n + 1))
    s = 0; g = 1
    for k in range(n + 1):
        if k: g = g * (3*k) * (3*k-1) * (3*k-2) // k**3
        s += comb(n, k) * (-1)**k * g * 27**(n - k)
    return s
def check(fam, p):
    a, r, D, c = (Fr(1, 2), 16, -4, 256) if fam == 32 else (Fr(1, 3), 27, -3, 729)
    b = 1 - a; M3 = p**3; M2 = p * p; m = md(-a, p); mp = p - 1 - m; e = (a + m) / p; ep = 1 - e
    al = lambda k: poch(a, k) / factorial(k); be = lambda k: poch(b, k) / factorial(k)
    P = md(H(m), M2); S = md(H2(m), p); Sh = md(H2(m // 2), p); X = md(sum(Fr(1 + 2*(-1)**j, j*j) for j in range(1, mp + 1)), p)
    ex = lambda x: (1 + x + x * x * pow(2, -1, M3)) % M3
    E, EP = md(e, M3), md(ep, M3)
    g1 = (md(al(p)**2 + be(p), M3) - (E * E * ex(2*p*P + p*p*S*md(2*e + 1, M3)) + EP * ex(p*P + p*p*S*md(e - Fr(1, 2), M3)))) % M3 == 0
    ck = lambda k: md(-e * H(m) + (1 + e) * H(m - k) - H(k - 1), p)
    g2 = all((md(al(k)**2 * be(p - k), M3) - (-p * EP * (-1)**k * comb(m, k) * pow(k, -1, M3) * (1 + p * ck(k)))) % M3 == 0 for k in range(1, m + 1))
    g3 = all((md(al(k)**2 * be(p - k), M3) - p*p*md(e*e, p) * (-1)**(p - k) * pow((p - k)**2 * comb(mp, p - k), -1, p)) % M3 == 0 for k in range(m + 1, p))
    Q = ((pow(r, p - 1, M3) - 1) // p) % M2; t = (Q + 2 * P) % M2 // p
    ee, eep = md(e, p), md(ep, p)
    Om = ((eep + ee*ee) * (t - 2*P*P) + (2*ee**3 + ee*ee - 2*eep) * S + eep * (1 + ee) * Sh + ee*ee * X) % p
    alpha = ((comb(2*p, p) * u(fam, p) - 2 * u(fam, 1)) // p**2) % p
    chi = int(sp.kronecker_symbol(D, p)); L = Lval(D, p)
    return g1, g2, g3, (2 * r * Om - alpha) % p == 0, (alpha - c * chi * L) % p == 0
if __name__ == '__main__':
    print('identities (a)-(d) and sum (-1)^k C(n,k) H_k = -1/n, n <= 60:', identities())
    for fam in (32, 54):
        res = [check(fam, p) for p in sp.primerange(5, int(sys.argv[1]))]
        print(f'Leg{fam}', 'groups k=0,p / 1..m / m+1..p-1, assembly, alpha law:', [f'{sum(x[i] for x in res)}/{len(res)}' for i in range(5)], flush=True)
    res = []
    for p in sp.primerange(5, 300):
        u1039 = sum(comb(p, k)**2 * comb(2*k, k) for k in range(p + 1))
        al = ((comb(2*p, p) * u1039 - 6) // p**2) % p
        S = sum(comb(2*k, k) * pow(k*k, -1, p) for k in range(1, p)) % p
        res.append(((al - 2*S) % p == 0, (al - 9 * int(sp.kronecker_symbol(-3, p)) * Lval(-3, p)) % p == 0))
    print('(10,3,9): alpha_p == 2 sum binom(2k,k)/k^2, alpha_p == 9 chi_-3 L (5 <= p < 300):', [f'{sum(x[i] for x in res)}/{len(res)}' for i in range(2)])
