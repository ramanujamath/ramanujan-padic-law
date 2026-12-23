"""Round 11 for (17,6,72) (E): lem:franelreflw, prop:dLambda, prop:defkernel in sec/digits.tex.
y_k(w): deformed (Frobenius) Franel coefficients, (k+w)^2 y_k = (7(k+w)(k+w-1)+2) y_{k-1} + 8(k+w-1)^2 y_{k-2}, y_0=1, y_{-1}=0;
S_k(w): same recurrence, S_0=0, S_1=1.  All checks mod p, as power series in w truncated at w^N."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from f72_DL_fast import primes, bmod
from conditions_fast import sums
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
    def neg(A): return [c * (-1) ** i % P for i, c in enumerate(A)]
    def sc(c, A): return [c * a % P for a in A]
    one = [1] + [0] * (N - 1); Z = [0] * N
    def sols(s):
        y = [one]; S = [Z[:], one]
        for r in range(1, p):
            x = lin(r, s); x1 = lin(r - 1, s); t = add(mul(lin(7 * r, 7 * s), x1), sc(2, one))
            ix2 = inv(mul(x, x)); x1s = mul(x1, x1)
            st = lambda a, b: mul(add(mul(t, a), mul(x1s, b), 8), ix2)
            y.append(st(y[-1], y[-2] if r >= 2 else Z))
            if r >= 2: S.append(st(S[-1], S[-2]))
        return y, S
    y, S = sols(1); ym, Sm = sols(-1)
    alpha = y[p - 1]; beta = add(sc(-8, y[p - 2]), mul(alpha, ym[1]), -1)
    out = {}
    # (1) deformed reflection
    out['refl'] = all(add(sc(pow(-8, k, P), y[p - 1 - k]), add(mul(alpha, ym[k]), mul(beta, Sm[k])), -1) == Z for k in range(p))
    s = sums(p); B = bmod(p) % p; q = s['q'] % p
    # (2) alpha, beta
    out['alpha'] = alpha[:3] == [1, q, q * q * I(2) % P]
    out['beta'] = beta == mul(sc(-7, [0, 0, 1] + [0] * (N - 3)), inv(mul(lin(1, -1), lin(1, -1))))
    # (3) Psi identity
    Psi = one
    for r in range(1, p): Psi = add(Psi, mul(mul(lin(0, 1), inv(lin(-r, 1))), sc(pow(8, -r, P), neg(y[r]))))
    Lam = Z; Sig = Z
    for k in range(p - 1):
        Lam = add(Lam, sc((-1) ** k, mul(y[k], inv(lin(k + 1, 1)))))
        Sig = add(Sig, sc((-1) ** k, mul(S[k], inv(lin(k + 1, 1)))))
    X = lin(0, 1)
    rhs = add(add(one, mul(neg(alpha), mul(X, Lam))), mul(neg(beta), mul(X, Sig)))
    out['Psi'] = rhs[:4] == Psi[:4] and (Psi[3] - (s['BKK'] - s['BaK'] + s['Baa'])) % p == 0
    out['sig'] = (Sig[0] - 7 * B * I(16)) % p == 0
    # (4) lambda_0, lambda_1, and (d) <=> lambda_2 == -q^3/6 + 53B/16
    out['lam01'] = (Lam[0] + q) % p == 0 and (Lam[1] + q * q * I(2)) % p == 0
    out['lam2'] = (Lam[2] - (-q ** 3 * I(6) + 53 * B * I(16))) % p == 0
    out['d'] = (Psi[3] - (-q ** 3 * I(6) + B * I(4))) % p == 0
    # (5) deformed kernel at n=p: sum_{m<p} (2m+2u+1) At_m(u) == 2u alpha(u) E_{p-1}(u) + 2u^2 sum_{k<=p-2} (-1)^k E_k(u) y_k(u)/(k+1+u)
    def poch(a, b, n):
        r = one
        for j in range(n): r = mul(r, lin(a + j, b))
        return r
    fac = [1]
    for j in range(1, 2 * p): fac.append(fac[-1] * j % P)
    LHS = Z
    for m in range(p):
        At = Z
        for k in range(m + 1): At = add(At, mul(mul(poch(1, 2, m + k), inv(sc(fac[m - k], mul(poch(1, 1, k), poch(1, 1, k))))), y[k]))
        LHS = add(LHS, mul(lin(2 * m + 1, 2), At))
    E = lambda k: mul(sc(fac[k], poch(1, 2, k)), inv(mul(poch(1, 1, k), poch(1, 1, k))))
    R = mul(sc(2, mul(X, alpha)), E(p - 1))
    for k in range(p - 1): R = add(R, sc(2 * (-1) ** k, mul(mul(X, X), mul(E(k), mul(y[k], inv(lin(k + 1, 1)))))))
    out['kernel'] = LHS == R
    # (7) deformed Apery sum and Apery's b_n
    A = [one]
    for n in range(1, p):
        x = lin(n, 1); x1 = lin(n - 1, 1); prev2 = A[-2] if n >= 2 else Z
        t = mul(lin(2 * n - 1, 2), add(mul(lin(17 * n, 17), x1), sc(5, one)))
        A.append(mul(add(mul(t, A[-1]), mul(mul(mul(x1, x1), x1), prev2), -1), inv(mul(mul(x, x), x))))
    SA = Z
    for m in range(p): SA = add(SA, mul(lin(2 * m + 1, 2), A[m]))
    b = [0, 6]
    for n in range(2, p): b.append(((2 * n - 1) * (17 * n * n - 17 * n + 5) * b[-1] - (n - 1) ** 3 * b[-2]) * I(n ** 3) % P)
    out['SA'] = SA[:4] == [0, 2, 0, 0]
    out['Sb'] = sum((2 * m + 1) * b[m] for m in range(p)) % p == 0
    return out
for p in primes(11, 70):
    print(p, check(p))
# (6) exact over Q: At_n(u) - A_n(u) = (b_n/6) u^3 + O(u^4), n <= 8
def qcheck(M=8, NN=5):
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
    y = [one]
    for r in range(1, M + 1):
        x = lin(r, 1); x1 = lin(r - 1, 1); t = add(mul(lin(7 * r, 7), x1), [Fr(2)] + [Fr(0)] * (NN - 1))
        y.append(mul(add(mul(t, y[-1]), mul(mul(x1, x1), y[-2] if r >= 2 else Z), 8), inv(mul(x, x))))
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
        for k in range(n + 1): T = add(T, mul(mul(poch(1, 2, n + k), inv(mul(mul(poch(1, 1, k), poch(1, 1, k)), lin(fac(n - k), 0)))), y[k]))
        D = add(T, A[n], -1); ok = ok and D[:4] == [0, 0, 0, b[n] / 6]
    return ok
print('(6) exact over Q, n<=8: At_n(u)-A_n(u) == (b_n/6)u^3 mod u^4:', qcheck())
