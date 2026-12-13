"""Families F(x) = Z = sum u_n x^n from eta quotients on Gamma_0(N): x a Hauptmodul (eta quotient, x = q + ...,
a single simple pole at one cusp), Z a weight-2 eta quotient holomorphic at all cusps with Z = 1 + O(q), or an
Eisenstein combination sum_d c_d d E_2(d tau). u_n is made integral by rescaling x -> x/k when possible.
Used for the levels 12 and 18 part of notes/apery_like_survey.md."""
import itertools, math
from fractions import Fraction as Fr
import numpy as np
import sympy as sp

def ligozat_matrix(N):
    ds = sp.divisors(N)
    # order at cusp of denominator d (times 24*d*gcd(d,N/d)/N)  -> integer linear form in r
    M = np.array([[math.gcd(d, de) ** 2 * (N // de) for de in ds] for d in ds], dtype=np.int64)
    scale = [24 * d * math.gcd(d, N // d) for d in ds]   # order = (M r)/scale  (using r_de/de = r_de*(N/de)/N)
    return ds, M, scale

def enumerate_eta(N, weight, lead, R):
    """eta quotients prod eta(d tau)^{r_d}: sum r_d = 2*weight, sum d r_d = 24*lead; returns list of (r, orders)"""
    ds, M, scale = ligozat_matrix(N); k = len(ds); out = []
    rng = np.arange(-R, R + 1)
    grids = np.array(np.meshgrid(*([rng] * (k - 1)), indexing='ij')).reshape(k - 1, -1).T
    last = 2 * weight - grids.sum(1)
    ok = np.abs(last) <= R
    G = np.concatenate([grids[ok], last[ok, None]], 1)
    G = G[(G * np.array(ds)).sum(1) == 24 * lead]
    num = G @ M.T                     # shape (cands, cusps)
    for row, nu in zip(G, num):
        orders = [Fr(int(v), s) for v, s in zip(nu, scale)]
        out.append((dict(zip(ds, map(int, row))), orders))
    return ds, out

def qexp_eta(r, Nq):
    """q-expansion of prod_n (1-q^{dn})^{r_d} (the q^{sum d r_d/24} factor omitted)"""
    s = [0] * Nq; s[0] = 1
    for d, e in r.items():
        for n in range(1, Nq):
            if d * n >= Nq: break
            for _ in range(abs(e)):
                if e > 0:
                    for i in range(Nq - 1, d * n - 1, -1): s[i] -= s[i - d * n]
                else:
                    for i in range(d * n, Nq): s[i] += s[i - d * n]
    return s
