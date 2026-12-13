"""Antisymmetric p-adic log features of elements of real/imaginary quadratic fields, and a fit of the p^2 term
of a C(2n,n)-type series against elements built from t0 (x(t0) = z, x = t(1-at+ct^2)/(1-ct^2)^2)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import *
def blog(u, v, w, m, p):
    """alpha = (u + v sqrt m)/w;  alpha^(p^2-1) == 1 + p (a + b sqrt m) (mod p^2); returns (a, b) mod p, or None"""
    M = p * p
    if w % p == 0 or (u * u - m * v * v) % p == 0: return None
    def mulq(x, y): return ((x[0] * y[0] + m * x[1] * y[1]) % M, (x[0] * y[1] + x[1] * y[0]) % M)
    r = (1, 0); b = (u % M, v % M); e = p * p - 1
    while e:
        if e & 1: r = mulq(r, b)
        b = mulq(b, b); e >>= 1
    winv = pow(pow(w, p * p - 1, M), -1, M)
    r = (r[0] * winv % M, r[1] * winv % M)
    assert (r[0] - 1) % p == 0 and r[1] % p == 0
    return ((r[0] - 1) // p % p, r[1] // p % p)
