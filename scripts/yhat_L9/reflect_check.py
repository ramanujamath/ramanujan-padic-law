"""Exact check: hat sigma_k(-N) = c^{k+1-N} beta_k(-N) (st_{N-1-k} u_{N-1} - u_{N-1-k} st_{N-1})."""
from fractions import Fraction as Fr
import sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from closed_check import sig_rec, poch

def zag(abc, N):
    a, b, c = abc
    u = [Fr(1), Fr(b)]; t = [Fr(0), Fr(1, 2)]
    for n in range(2, N):
        for y in (u, t):
            y.append(((a*n*n - a*n + b)*y[n-1] - c*(n-1)**2*y[n-2]) / (n*n))
    return u, t

a, b, c = 9, 3, 27
for N in range(3, 14):
    w = Fr(-N)
    sg = sig_rec(w, N)            # k = 0..N-1
    u, t = zag((a, b, c), N)
    ok = True
    for k in range(N):
        beta = Fr(4)**k * poch(Fr(1, 2)+w, k) / poch(1+w, k)
        rhs = Fr(c)**(k+1-N) * beta * (t[N-1-k]*u[N-1] - u[N-1-k]*t[N-1])
        ok &= (rhs == sg[k])
    print(N, ok)
N = 7; w = Fr(-N); sg = sig_rec(w, N); u, t = zag((a, b, c), N)
for k in range(N):
    beta = Fr(4)**k * poch(Fr(1, 2)+w, k) / poch(1+w, k)
    rhs = Fr(c)**(k+1-N) * beta * (t[N-1-k]*u[N-1] - u[N-1-k]*t[N-1])
    print(k, sg[k], rhs, sg[k]/rhs if rhs else None)
