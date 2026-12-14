"""Companion generating function y = sum C(2k,k) w_k x^k (D y = 2x) in the mirror coordinate q.
Checks theta_q x / x = F sqrt(P),  theta_q^3(y/F) = 2 x h,  h = F theta_q x / x  Hecke-eigen Eisenstein of weight 4."""
import os, sys
from fractions import Fraction as Fr
from math import comb, gcd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h1_frobenius as H
N = 30
def mul(A, B):
    C = [Fr(0)] * N
    for i, a in enumerate(A):
        if a:
            for j in range(N - i): C[i + j] += a * B[j]
    return C
def inv(A):
    R = [Fr(0)] * N; R[0] = 1 / A[0]
    for n in range(1, N): R[n] = -sum(A[k] * R[n - k] for k in range(1, n + 1)) / A[0]
    return R
def exp0(A):
    R = [Fr(0)] * N; R[0] = Fr(1); dA = [k * A[k] for k in range(N)]
    for n in range(1, N): R[n] = sum(dA[k] * R[n - k] for k in range(1, n + 1)) / n
    return R
def compose(A, B):
    R = [Fr(0)] * N; P = [Fr(1)] + [Fr(0)] * (N - 1)
    for k in range(N):
        if A[k]: R = [r + A[k] * pp for r, pp in zip(R, P)]
        P = mul(P, B)
    return R
def revert(X):
    Q = [Fr(0), Fr(1)] + [Fr(0)] * (N - 2)
    for _ in range(N):
        C = compose(X, Q); err = [C[k] - (1 if k == 1 else 0) for k in range(N)]
        if not any(err): break
        Q = [Q[k] - err[k] for k in range(N)]
    return Q
def run(a, b, c):
    r = H.r_coeffs(a, b, c, N, 2)
    F0 = [r[n][0] for n in range(N)]; F1 = [r[n][1] for n in range(N)]
    xq = revert([Fr(0)] + exp0(mul(F1, inv(F0)))[:N - 1])
    F = compose(F0, xq)
    w = [Fr(0), Fr(1)]
    for n in range(2, N):
        m = n - 1; w.append(((a*m*m + a*m + b) * w[-1] - c*m*m * w[-2]) / (n * n))
    y = compose([comb(2*k, k) * w[k] for k in range(N)], xq)
    g = mul(y, inv(F)); E = [k**3 * g[k] for k in range(N)]
    xo = xq[1:] + [Fr(0)]; tx = [(k + 1) * xq[k + 1] for k in range(N - 1)] + [Fr(0)]
    lx = mul(tx, inv(xo)); h = mul(F, lx)
    P = compose([Fr(1), Fr(-4*a), Fr(16*c)] + [Fr(0)] * (N - 3), xq)
    r2 = mul(mul(lx, inv(F)), mul(lx, inv(F)))
    ok1 = all(r2[k] == P[k] for k in range(N - 2))
    Eq = mul(E[1:] + [Fr(0)], inv(xo)); ok2 = all(Eq[k] == 2 * h[k] for k in range(N - 2))
    A_ = [h[n] / h[1] for n in range(N - 1)]
    mult = all(A_[m*n] == A_[m] * A_[n] for m in range(2, N) for n in range(2, N) if m*n < N - 1 and gcd(m, n) == 1)
    ap = {p: A_[p] / (1 + p**3) for p in (2, 3, 5, 7, 11, 13, 17, 19, 23)}
    return ok1, ok2, mult, ap
if __name__ == '__main__':
    for nm, abc in [('6A', (7, 2, -8)), ('(10,3,9)', (10, 3, 9)), ('L5', (11, 3, -1)), ('L8', (12, 4, 32)), ('(17,6,72)', (17, 6, 72))]:
        ok1, ok2, mult, ap = run(*abc)
        print(nm, 'thx/x=F sqrtP:', ok1, ' theta^3(y/F)=2xh:', ok2, ' h multiplicative:', mult, ' a_p/(1+p^3):', {p: str(v) for p, v in ap.items()})
