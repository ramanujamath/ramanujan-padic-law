"""Proof check for thm:leg192 (round 26, 2026-12-19): Conjecture A for the Leg32 series at z = -1/192.
Sigma_p = sum_{k<=n} (6k+1) C(2k,k)^3 256^{-k} sum_{j<=k} e_j,  e_j = 16^j/(j^2 C(2j,j)^2),  n = (p-1)/2.
Steps (each checked here):
 (1) WZ pair (symbolic): H = (1/2)_n (1/2)_{n+k} (1/2)_{n-k} / (4^n n!^2 (n-k)! (1/2)_k),
     F = (6n-2k+1) H,  G = 16 n^2 H/(2n+2k-1):  F(n,k-1) - F(n,k) = G(n+1,k) - G(n,k).
     Hence P_{m-1} := sum_{n<m} a_n = sum_{k=1}^m G(m,k)  (exact, checked m <= 30).
 (2) Sigma_p == -sum_{1<=k<=j, j+k<=n+1} e_j G(j,k)  (mod p).
 (3) e_j G(j,k) = 8 (1/2)_{j+k-1} (1/2)_{j-k} / (4^j (1/2)_j (j-k)! (1/2)_k)  (exact).
 (4) Sigma_p == 8 sum_k (-1)^k/(k C(2k,k)) [y^{n+1-2k}] (1-y)^{-k} (1-y/4)^n  (mod p).
 (5) sum_{k>=1} (-1)^k u^k/(k C(2k,k)) = y log(1-y)/(2-y) at u = y^2/(1-y)  (power series, checked to y^60).
 (6) Sigma_p == 4 sum_{m=1}^{n} ((-1)^m - 3^m)/m  (mod p).
 (7) == 12 b_3(p),  (2+sqrt3)^{p^2-1} = 1 + p(a + b_3(p) sqrt3) mod p^2.
Usage: python3 scripts/leg32_192_wz_proof.py [PMAX]"""
import sys, os
from fractions import Fraction as Fr
from math import comb, factorial
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from leg_goodside_classical import Sigma, qlog, md
def rf(a, m):
    r = Fr(1); a = Fr(a)
    for i in range(m): r *= a + i
    return r
h = Fr(1, 2)
def H(n, k): return Fr(0) if k > n or k < 0 else rf(h, n) * rf(h, n + k) * rf(h, n - k) / (Fr(4) ** n * factorial(n) ** 2 * factorial(n - k) * rf(h, k))
def F(n, k): return (6 * n - 2 * k + 1) * H(n, k)
def G(n, k): return Fr(0) if n == 0 else 16 * n * n * H(n, k) / (2 * n + 2 * k - 1)
def e(j): return Fr(16 ** j, j * j * comb(2 * j, j) ** 2)
def a(k): return (6 * k + 1) * Fr(comb(2 * k, k) ** 3, 256 ** k)
def main():
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    # (1) WZ identity: after division by H(n,k) it is a polynomial identity of degree <= 6 in n and k,
    # so exact equality on the grid 0 <= k <= n <= 40 (with the k > n convention F = 0) proves it.
    ok = all(F(m, kk - 1) - F(m, kk) == G(m + 1, kk) - G(m, kk) for m in range(0, 41) for kk in range(1, m + 1))
    print('(1) WZ identity on 0<k<=n<=40:', ok)
    print('    F(n,0) = a_n for n<20:', all(F(m, 0) == a(m) for m in range(20)),
          '; P_{m-1} = sum_k G(m,k) for m<=30:', all(sum(a(i) for i in range(m)) == sum(G(m, j) for j in range(1, m + 1)) for m in range(1, 31)))
    print('(3) e_j G(j,k) formula:', all(e(j) * G(j, kk) == 8 * rf(h, j + kk - 1) * rf(h, j - kk) / (Fr(4) ** j * rf(h, j) * factorial(j - kk) * rf(h, kk)) for j in range(1, 20) for kk in range(1, j + 1)))
    # (5)
    y = sp.symbols('y'); N = 60
    u = y ** 2 / (1 - y)
    A = sum((-1) ** kk * u ** kk / (kk * sp.binomial(2 * kk, kk)) for kk in range(1, N // 2 + 2))
    diff = sp.series(A - y * sp.log(1 - y) / (2 - y), y, 0, N).removeO()
    print('(5) generating function identity to y^%d:' % N, sp.expand(diff) == 0)
    bad = {2: 0, 4: 0, 6: 0, 7: 0}; tot = 0
    for p in sp.primerange(5, PMAX):
        if p == 3: continue
        nn = (p - 1) // 2; S = Sigma(53, p); tot += 1
        s2 = -sum(e(j) * G(j, kk) for kk in range(1, nn + 1) for j in range(kk, nn + 2 - kk))
        bad[2] += md(s2, p) != S
        def cf(Nn, kk): return sum(Fr(comb(nn, i)) * Fr(-1, 4) ** i * comb(kk - 1 + Nn - i, kk - 1) for i in range(0, min(nn, Nn) + 1))
        s4 = 8 * sum(Fr((-1) ** kk, kk * comb(2 * kk, kk)) * cf(nn + 1 - 2 * kk, kk) for kk in range(1, (nn + 1) // 2 + 1))
        bad[4] += md(s4, p) != S
        s6 = 4 * sum(((-1) ** m - pow(3, m, p)) * pow(m, -1, p) for m in range(1, nn + 1)) % p
        bad[6] += s6 != S
        bad[7] += (12 * qlog(3, (2, 1), p)) % p != S
    print('(2),(4),(6),(7) mismatches for 5 <= p < %d (%d primes):' % (PMAX, tot), bad)
if __name__ == '__main__':
    main()
