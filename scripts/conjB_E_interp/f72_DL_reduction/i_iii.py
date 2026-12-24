"""Round 14 for (17,6,72) (E): prop:iproved, prop:alphaharm in sec/digits.tex.
(0) Lemma interp6A4(1) with finite sums, exactly over Q mod v^4, n<=10: y_n == (4T^(1/2)_n - T^(0)_n)/3.
(1) (p+w)^2 y_p(w) == 7w^2 mod (p,w^3) via T^(0)_p - 4w^2 sigma_p (also checked directly).
(2) y_{p-1}(w) == (1/3) sum_{k<p} (-1)^k [4 prod_{i<=k}((1-w/2i)/(1+w/2i))^3 - prod_{i<=k}(1-w/i)^3] mod (p,w^4).
(3) A == C == B/4, D == -q2^3/3 - 7B/24, and [w^3]y_{p-1} == q^3/6+27B/16 <=> D-congruence. 11<=p<400."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from f72_DL_fast import primes, bmod
from fractions import Fraction as Fr
from math import comb
N = 4
def qser():
    def mul(A, B): return [sum(A[i] * B[n - i] for i in range(n + 1)) for n in range(N)]
    def inv(A):
        r = [1 / Fr(A[0])]
        for n in range(1, N): r.append(-sum(A[i] * r[n - i] for i in range(1, n + 1)) * r[0])
        return r
    def lin(a, b): return [Fr(a), Fr(b)] + [Fr(0)] * (N - 2)
    def add(A, B, c=1): return [a + c * b for a, b in zip(A, B)]
    one = [Fr(1)] + [Fr(0)] * (N - 1); Z = [Fr(0)] * N
    def poch(a, b, n):
        r = one
        for j in range(n): r = mul(r, lin(a + j, b))
        return r
    y = [one]
    for r in range(1, 11):
        x = lin(r, 1); x1 = lin(r - 1, 1); t = add(mul(lin(7 * r, 7), x1), [Fr(2)] + [Fr(0)] * (N - 1))
        y.append(mul(add(mul(t, y[-1]), mul(mul(x1, x1), y[-2] if r >= 2 else Z), 8), inv(mul(x, x))))
    ok = True
    for n in range(11):
        T = {}
        for lam in (Fr(1, 2), Fr(0)):
            s = Z
            for k in range(n + 1):
                c = mul(poch(1, 1, n), inv(mul(poch(1, lam, k), poch(1, 1 - lam, n - k))))
                s = add(s, mul(mul(c, c), c))
            T[lam] = s
        ok = ok and add([4 * a / 3 for a in T[Fr(1, 2)]], [a / 3 for a in T[Fr(0)]], -1) == y[n]
    return ok
print('(0) Lemma interp6A4(1), finite sums, n<=10, mod v^4:', qser())
ok = True
for p in primes(11, 400):
    P = p; I = lambda z: pow(z % P, -1, P)
    def mul(A, B): return [sum(A[i] * B[n - i] for i in range(n + 1)) % P for n in range(N)]
    def inv(A):
        r = [I(A[0])]
        for n in range(1, N): r.append((-sum(A[i] * r[n - i] for i in range(1, n + 1))) * r[0] % P)
        return r
    def add(A, B, c=1): return [(a + c * b) % P for a, b in zip(A, B)]
    def lin(a, b): return [a % P, b % P] + [0] * (N - 2)
    def sc(c, A): return [c * a % P for a in A]
    one = [1] + [0] * (N - 1); Z = [0] * N
    y = [one]
    for r in range(1, p):
        x = lin(r, 1); x1 = lin(r - 1, 1); t = add(mul(lin(7 * r, 7), x1), sc(2, one))
        y.append(mul(add(mul(t, y[-1]), mul(mul(x1, x1), y[-2] if r >= 2 else Z), 8), inv(mul(x, x))))
    Qp = add(mul(add(mul(lin(7 * p, 7), lin(p - 1, 1)), sc(2, one)), y[p - 1]), sc(8, mul(mul(lin(p - 1, 1), lin(p - 1, 1)), y[p - 2])))
    ok &= Qp[:3] == [0, 0, 7]
    E1 = one; E0 = one; al = Z
    for k in range(p):
        if k:
            E1 = mul(E1, mul(lin(1, -I(2 * k)), inv(lin(1, I(2 * k))))); E0 = mul(E0, lin(1, -I(k)))
        al = add(al, sc((-1) ** k * I(3), add(sc(4, mul(mul(E1, E1), E1)), mul(mul(E0, E0), E0), -1)))
    ok &= al == y[p - 1]
    B = bmod(p) % p; q2 = (pow(2, p - 1, p * p) - 1) // p % p; q = 3 * q2 % p
    H = [0] * p; H2 = [0] * p
    for k in range(1, p): H[k] = (H[k - 1] + I(k)) % p; H2[k] = (H2[k - 1] + I(k * k)) % p
    e2 = [0] * p
    for k in range(1, p): e2[k] = (e2[k - 1] + H[k - 1] * I(k)) % p
    A = sum((-1) ** m * H[m - 1] * I(m * m) for m in range(1, p)) % p
    C = sum((-1) ** m * H2[m - 1] * I(m) for m in range(1, p)) % p
    Dd = sum((-1) ** m * e2[m - 1] * I(m) for m in range(1, p)) % p
    ok &= (A - B * I(4)) % p == 0 and (C - B * I(4)) % p == 0 and (Dd + q2 ** 3 * I(3) + 7 * B * I(24)) % p == 0
    ok &= (y[p - 1][3] - (q ** 3 * I(6) + 27 * B * I(16))) % p == 0
print('(1)-(3) at all primes 11<=p<400:', ok)
