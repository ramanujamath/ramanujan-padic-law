"""Round 12 for (17,6,72) (E): obs:f72dclosed, lem:betayp in sec/digits.tex. Notation of deformed_reflection.py.
Checks mod p, 11 <= p < 200:
 alpha_p(w) == exp(qw) + (27/16) B w^3 mod w^4;  (p+w)^2 y_p(w) == 7 w^2 mod w^5 (equivalently beta_p == -7w^2/(1-w)^2);
 lambda_2 == -q^3/6 + 53B/16;  HS = sum_{k<=p-2} (-1)^k H2_k f_k/(k+1) == B/2;
 sum_{m<p}(2m+2u+1) A_m(u) == 2u + (17/2) B u^4 and sum_{m<p}(2m+2u+1) At_m(u) == 2u + 9B u^4 mod u^5.
Exact over Q: sum_k [C(n+u,k+u)^2 C(n+k+2u,k+u)^2 normalized] = A_n(u) + (7 b_n/6) u^3 + O(u^4), n <= 7."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from f72_DL_fast import primes, bmod
from fractions import Fraction as Fr
N = 5
def check(p):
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
    q = (pow(8, p - 1, p * p) - 1) // p % p; B = bmod(p) % p
    ex = [1, q, q * q * I(2) % P, (q ** 3 * I(6) + 27 * B * I(16)) % P]
    out = {'alpha': y[p - 1][:4] == ex}
    Qp = add(mul(add(mul(lin(7 * p, 7), lin(p - 1, 1)), sc(2, one)), y[p - 1]), sc(8, mul(mul(lin(p - 1, 1), lin(p - 1, 1)), y[p - 2])))
    out['yp'] = Qp == [0, 0, 7, 0, 0]
    Lam = Z; H2 = 0; HS = 0
    E = lambda k: None
    for k in range(p - 1):
        Lam = add(Lam, sc((-1) ** k, mul(y[k], inv(lin(k + 1, 1)))))
        if k > 0: H2 = (H2 + I(k * k)) % P
        HS = (HS + (-1) ** k * H2 * y[k][0] * I(k + 1)) % P
    out['lam2'] = (Lam[2] - (-q ** 3 * I(6) + 53 * B * I(16))) % P == 0
    out['HS'] = (HS - B * I(2)) % P == 0
    A = [one]
    for n in range(1, p):
        x = lin(n, 1); x1 = lin(n - 1, 1); prev2 = A[-2] if n >= 2 else Z
        t = mul(lin(2 * n - 1, 2), add(mul(lin(17 * n, 17), x1), sc(5, one)))
        A.append(mul(add(mul(t, A[-1]), mul(mul(mul(x1, x1), x1), prev2), -1), inv(mul(mul(x, x), x))))
    SA = Z
    for m in range(p): SA = add(SA, mul(lin(2 * m + 1, 2), A[m]))
    out['SA'] = SA == [0, 2, 0, 0, 17 * B * I(2) % P]
    def poch(a, b, n):
        r = one
        for j in range(n): r = mul(r, lin(a + j, b))
        return r
    fac = [1]
    for j in range(1, 2 * p): fac.append(fac[-1] * j % P)
    St = Z
    for m in range(p):
        At = Z
        for k in range(m + 1): At = add(At, mul(mul(poch(1, 2, m + k), inv(sc(fac[m - k], mul(poch(1, 1, k), poch(1, 1, k))))), y[k]))
        St = add(St, mul(lin(2 * m + 1, 2), At))
    out['St'] = St == [0, 2, 0, 0, 9 * B % P]
    return out
bad = [p for p in primes(11, 200) if not all(check(p).values())]
print('closed forms at all primes 11<=p<200:', not bad, bad)
def qcheck(M=7, NN=5):
    def mul(A, B): return [sum(A[i] * B[n - i] for i in range(n + 1)) for n in range(NN)]
    def inv(A):
        r = [1 / Fr(A[0])]
        for n in range(1, NN): r.append(-sum(A[i] * r[n - i] for i in range(1, n + 1)) * r[0])
        return r
    def lin(a, b): return [Fr(a), Fr(b)] + [Fr(0)] * (NN - 2)
    def add(A, B, c=1): return [a + c * b for a, b in zip(A, B)]
    one = [Fr(1)] + [Fr(0)] * (NN - 1); Z = [Fr(0)] * NN
    def poch(a, b, n):
        r = one
        for j in range(n): r = mul(r, lin(a + j, b))
        return r
    A = [one]
    for n in range(1, M + 1):
        x = lin(n, 1); x1 = lin(n - 1, 1)
        t = mul(lin(2 * n - 1, 2), add(mul(lin(17 * n, 17), x1), [Fr(5)] + [Fr(0)] * (NN - 1)))
        A.append(mul(add(mul(t, A[-1]), mul(mul(mul(x1, x1), x1), A[-2] if n >= 2 else Z), -1), inv(mul(mul(x, x), x))))
    b = [Fr(0), Fr(6)]
    for n in range(2, M + 1): b.append(((2 * n - 1) * (17 * n * n - 17 * n + 5) * b[-1] - (n - 1) ** 3 * b[-2]) / Fr(n ** 3))
    fac = lambda n: 1 if n <= 1 else n * fac(n - 1)
    ok = True
    for n in range(M + 1):
        T = Z
        for k in range(n + 1):
            w = mul(poch(1, 2, n + k), inv(mul(mul(poch(1, 1, k), poch(1, 1, k)), lin(fac(n - k), 0)))); T = add(T, mul(w, w))
        ok = ok and add(T, A[n], -1)[:4] == [0, 0, 0, 7 * b[n] / 6]
    return ok
print('shifted Apery binomial sum = A_n(u) + (7b_n/6)u^3 mod u^4, n<=7:', qcheck())
