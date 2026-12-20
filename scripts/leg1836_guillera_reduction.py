#!/usr/bin/env python3
"""Leg54 at z = 1/1836 (good side (51k+7) C(2k,k)^2 C(3k,k) (-1728)^-k, 108 w0 = -1/16): WZ pair and mod-p cut-off
(lem:leg1836red).

Kernel of Guillera, arXiv:0904.0406, eq. (22):
  B(n,k) = (1/2-k)_n (1/2+k)_n (1/3)_n (2/3)_n / ((1/2+k/2)_n (1+k/2)_n (1+k)_n n!) * (1/3)_k (2/3)_k / k!^2,
with (1/2+k/2)_n (1+k/2)_n = (1+k)_(2n)/4^n. Completed here (the paper leaves y and the coefficients open):
  G = (-1/16)^n B ((51n+7)(2n+1) + k(90n+24k+28))/(2n+k+1),  F = (-1/16)^n B n(96n-48k-32)/(2n-2k-1),
  G(n,k+1) - G(n,k) = F(n+1,k) - F(n,k),  G(n,0) = a_n,  F(0,k) = 0.
Checks: (a) the pair (solved symbolically, then the identity exactly for n<=6, k<=14);
(b) P_{m-1} = sum_{i<m} G(i,K) - sum_{k<K} F(m,k) exactly; e_j F(j,k) = T(j,k);
(c) Sigma_p == sum_{1<=j<=n, 0<=k<n} T(j,k) - E_n sum_{k<n} F(n+1,k)  (mod p), 5 <= p < LIMIT, p != 17,
    Sigma_p computed from its definition (exact rationals).
Output: data/anomalous/outside/leg1836_guillera_reduction.txt
"""
from fractions import Fraction as Fr
from math import comb, factorial as fa
import sys, os

def po(a, m):
    r = Fr(1)
    for i in range(m): r *= a + i
    return r
h, t1, t2 = Fr(1, 2), Fr(1, 3), Fr(2, 3)
def B(n, k): return po(h-k, n)*po(h+k, n)*po(t1, n)*po(t2, n)*Fr(4)**n/(po(1+k, 2*n)*po(1+k, n)*fa(n))*po(t1, k)*po(t2, k)/fa(k)**2
z = Fr(-1, 16)
def G(n, k): return z**n*B(n, k)*Fr((51*n+7)*(2*n+1) + k*(90*n+24*k+28), 2*n+k+1)
def F(n, k): return z**n*B(n, k)*Fr(n*(96*n-48*k-32), 2*n-2*k-1)
def a(k): return Fr((7+51*k)*comb(2*k, k)**2*comb(3*k, k), (-1728)**k)
def e(j): return Fr(27**j*fa(j)**3, j*j*fa(3*j))
def T(j, k): return Fr(-1, 4)**j*fa(j-1)*po(h-k, j-1)*po(h+k, j)*po(t1, k)*po(t2, k)*(48*j-24*k-16)/(po(1+k, 2*j)*po(1+k, j)*fa(k)**2)
def md(x, p):
    assert x.denominator % p != 0, (x, p)
    return x.numerator*pow(x.denominator, -1, p) % p

out = []
def log(s): print(s); out.append(s)

try:
    import sympy as sp
    n_, k_, y_ = sp.symbols('n k y'); c = sp.symbols('c0:6')
    rn = 4*(2*n_-2*k_+1)*(2*n_+2*k_+1)*(3*n_+1)*(3*n_+2)/(36*(2*n_+k_+1)*(2*n_+k_+2)*(n_+k_+1)*(n_+1))  # B(n+1,k)/B(n,k)
    rk = -(2*n_+2*k_+1)*(3*k_+1)*(3*k_+2)/(9*(2*n_-2*k_-1)*(2*n_+k_+1)*(n_+k_+1))                    # B(n,k+1)/B(n,k)
    R = lambda nn, kk: ((51*nn+7)*(2*nn+1) + kk*(c[0]*nn+c[1]*kk+c[2]))/(2*nn+kk+1)
    S = lambda nn, kk: nn*(c[3]*nn+c[4]*kk+c[5])/(2*nn-2*kk-1)
    num = sp.numer(sp.together(y_*rk*R(n_, k_+1) - R(n_, k_) - (z*rn*S(n_+1, k_) - S(n_, k_))))
    log("(a) solving for y and the coefficients: %s" % sp.solve(sp.Poly(sp.expand(num), n_, k_).coeffs(), [y_]+list(c), dict=True))
except ImportError:
    log("(a) sympy not available")
log("(a) exact WZ identity n<=6, k<=14: %s" % all(G(n, k+1)-G(n, k) == F(n+1, k)-F(n, k) for n in range(7) for k in range(15)))
log("(a) G(n,0) = a_n (n<12), F(0,k) = 0: %s" % (all(G(n, 0) == a(n) for n in range(12)) and all(F(0, k) == 0 for k in range(10))))
log("(b) partial sums: %s" % all(sum(a(i) for i in range(m)) == sum(G(i, K) for i in range(m)) - sum(F(m, k) for k in range(K))
                               for m in range(1, 9) for K in range(0, 14)))
log("(b) e_j F(j,k) = T(j,k): %s" % all(e(j)*F(j, k) == T(j, k) for j in range(1, 9) for k in range(16)))

LIM = int(sys.argv[1]) if len(sys.argv) > 1 else 200
def primes(a, b): return [p for p in range(a, b) if all(p % q for q in range(2, int(p**.5)+1))]
bad = 0; cnt = 0
for p in primes(5, LIM):
    if p == 17: continue
    n = (p-1)//2
    E = Fr(0); S = Fr(0)
    for k in range(n+1):
        if k: E += e(k)
        S += a(k)*E
    X = sum(T(j, k) for j in range(1, n+1) for k in range(n))
    Y = E*sum(F(n+1, k) for k in range(n))
    s0, s1 = md(S, p), md(X - Y, p)
    cnt += 1; bad += (s0 != s1)
    log("p=%d Sigma_p=%d  X-Y=%d  (X=%d, Y=%d) %s" % (p, s0, s1, md(X, p), md(Y, p), "ok" if s0 == s1 else "FAIL"))
log("(c): %d primes, %d failures" % (cnt, bad))
here = os.path.dirname(os.path.abspath(__file__))
open(os.path.join(here, '..', 'data', 'anomalous', 'outside', 'leg1836_guillera_reduction.txt'), 'w').write("\n".join(out)+"\n")
