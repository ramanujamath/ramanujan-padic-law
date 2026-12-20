"""Round 5 of the four-large-series thread: the companion block d2 of lem:natsplit transported to the good side (Leg54, Leg32).
varsigma_k(nu) (k >= -1): varsigma_{-1} = 1, varsigma_0 = 0, and the C-family recurrence at index k + nu for k >= 1, so that
  D_C[ sum_{k>=-1} varsigma_k x^{k+nu} ] = (nu-1)^3 x^{nu-1} - al0(nu) x^nu,  al0(nu) = 2(2nu-1)(a(nu-1)^2 + a(nu-1) + b).
Claim (exact, from D_C[(1-lam x)^{-1/2} Y(w)] = (1-lam x)^{-1/2} (D_g Y)(w), w = -x/(1-lam x), applied to Y = (-w)^nu sum Z_k w^k):
  varsigma_n(nu) = sum_{k=-1}^{n} (-1)^k lam^{n-k} C(n+nu-1/2, n-k) Z_k(nu),
  Z_{-1} = -1,  (k+nu)^3 Z_k - R(k-1+nu) Z_{k-1} = F_k,  R(t) = 6(2t+1)(3t+1)(3t+2) (Leg54), 8(2t+1)^3 (Leg32),
  F_k = -(nu-1)^3 C(nu-1/2+k, k+1) lam^{k+1} - al0(nu) C(nu-1/2+k, k) lam^k   (k >= 0).
Hence S_varsigma = sum_{n<p}(A+B(p+n)) varsigma_n(p) z^n = sum_{k=-1}^{p-1} (-1)^k Z_k(p) E_p(k),
  E_p(k) = sum_{n=max(k,0)}^{p-1} (A+B(p+n)) lam^{n-k} C(n+p-1/2, n-k) z^n,  and d2 = v_{p-1} z^p S_varsigma (lem:natsplit).
Checks both identities in exact rational arithmetic. Usage: python3 scripts/leg_transport_d2.py PMAX"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
from fit_p2 import SERIES
FAM = {'Leg (54,21,729)': (54, 21, 729, 108, lambda t: 6*(2*t+1)*(3*t+1)*(3*t+2)),
       'Leg (32,12,256)': (32, 12, 256, 64, lambda t: 8*(2*t+1)**3)}
def binom(x, j):
    r = Fr(1)
    for l in range(j): r = r * (x - l) / (l + 1)
    return r
def check(i, p):
    fam, z, A, B, D = SERIES[i]; a, b, c, lam, R = FAM[fam]; nu = Fr(p)
    # C side
    sg = {-1: Fr(1), 0: Fr(0)}
    for n in range(1, p):
        m = n + nu
        al = 2*(2*m-1)*(a*(m-1)**2 + a*(m-1) + b); be = 4*c*(m-1)*(2*m-3)*(2*m-1)
        sg[n] = (al*sg[n-1] - be*sg[n-2]) / m**3
    al0 = 2*(2*nu-1)*(a*(nu-1)**2 + a*(nu-1) + b)
    Z = {-1: Fr(-1)}
    for k in range(0, p):
        F = -(nu-1)**3 * binom(nu - Fr(1, 2) + k, k+1) * Fr(lam)**(k+1) - al0 * binom(nu - Fr(1, 2) + k, k) * Fr(lam)**k
        Z[k] = (F + R(k-1+nu) * Z[k-1]) / (k+nu)**3
    ok1 = all(sg[n] == sum((1 if k % 2 == 0 else -1) * Fr(lam)**(n-k) * binom(n + nu - Fr(1, 2), n-k) * Z[k] for k in range(-1, n+1)) for n in range(0, p))
    Ss = sum((A + B*(p+n)) * sg[n] * z**n for n in range(p))
    St = sum((1 if k % 2 == 0 else -1) * Z[k] * sum((A + B*(p+n)) * Fr(lam)**(n-k) * binom(n + nu - Fr(1, 2), n-k) * z**n for n in range(max(k, 0), p)) for k in range(-1, p))
    return ok1, Ss == St
if __name__ == '__main__':
    for i in range(53, 65):
        res = [check(i, p) for p in sp.primerange(5, int(sys.argv[1]))]
        print(i, SERIES[i][0], SERIES[i][1], 'varsigma transport', sum(r[0] for r in res), '/', len(res), ' S_varsigma', sum(r[1] for r in res), '/', len(res), flush=True)
