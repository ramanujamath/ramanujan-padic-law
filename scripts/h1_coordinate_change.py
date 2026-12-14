"""Route 2 probe: relate the 6A x-family (C(2n,n) x Franel-type (7,2,-8)) to Apery's zeta(3) family (17,5,1,0)
through their mirror maps: find w(x) with q_w(w(x)) = q_x(x)^k, test for an algebraic relation P(x, w) = 0."""
import sys, os
from fractions import Fraction as Fr
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h1_frobenius as H
M = 40
def mul(A, B): return [sum(A[i] * B[j - i] for i in range(j + 1)) for j in range(M)]
def inv(A):
    R = [Fr(0)] * M; R[0] = 1 / A[0]
    for n in range(1, M): R[n] = -sum(A[i] * R[n - i] for i in range(1, n + 1)) / A[0]
    return R
def th(A): return [n * A[n] for n in range(M)]
def expser(L):
    E = [Fr(0)] * M; E[0] = Fr(1)
    for n in range(1, M): E[n] = sum(k * L[k] * E[n - k] for k in range(1, n + 1)) / n
    return E
def mirror_from_r(r):
    F0 = [r[n][0] for n in range(M)]; F1 = [r[n][1] for n in range(M)]
    ell = mul(F1, inv(F0)); E = expser(ell)
    return [Fr(0)] + E[:M - 1]            # q = x * exp(ell)
def az_r(a, b, c, d):
    # (n+v)^3 r_n = (2(n+v)-1)(a(n+v-1)^2 + a(n+v-1) + b) r_{n-1} - (n+v-1)(c (n+v-1)^2 + d) r_{n-2}
    K = 2
    def lin(n0): return [Fr(n0), Fr(1)]
    def mv(P, Q): return [P[0] * Q[0], P[0] * Q[1] + P[1] * Q[0]]
    def iv(P): return [1 / P[0], -P[1] / P[0] ** 2]
    r = [[Fr(1), Fr(0)]]
    for n in range(1, M):
        w = lin(n); w1 = lin(n - 1)
        q = mv(w1, w1); q = [a * q[0] + a * w1[0] + b, a * q[1] + a * w1[1]]
        t1 = mv([Fr(2 * n - 1), Fr(2)], q)
        s = mv(w1, w1); s = [c * s[0] + d, c * s[1]]
        t2 = mv(w1, s)
        prev = r[n - 1]; prev2 = r[n - 2] if n >= 2 else [Fr(0), Fr(0)]
        rhs = [mv(t1, prev)[i] - mv(t2, prev2)[i] for i in range(2)]
        r.append(mv(rhs, iv(mv(mv(w, w), w))))
    return r
def compose(A, B):   # A(B(x)), B[0]=0
    out = [Fr(0)] * M; Bp = [Fr(1)] + [Fr(0)] * (M - 1)
    for k in range(M):
        if A[k]: out = [o + A[k] * b for o, b in zip(out, Bp)]
        Bp = mul(Bp, B)
    return out
def revert(A):   # inverse series, A[1] != 0
    Rv = [Fr(0), 1 / A[1]] + [Fr(0)] * (M - 2)
    for n in range(2, M):
        c = compose(A, Rv)[n]; Rv[n] = -c / A[1]
    return Rv
qx = mirror_from_r(H.r_coeffs(7, 2, -8, M, 2))
qw = mirror_from_r(az_r(17, 5, 1, 0))
print('q_x =', [int(c) for c in qx[:8]]); print('q_w =', [int(c) for c in qw[:8]])
qw_inv = revert(qw)
import itertools
for k in (1, 2, 3, 6, -1):
    # target: q_w(w) = q_x(x)^k (up to sign variants), k = -1 means q_w = -q_x
    if k > 0:
        tgt = [Fr(1)] + [Fr(0)] * (M - 1)
        for _ in range(k): tgt = mul(tgt, qx)
    else:
        tgt = [-c for c in qx]
    for sign in (1, -1):
        T = [sign ** n * c for n, c in enumerate(tgt)] if k > 0 else tgt
        wx = compose(qw_inv, T)
        # test algebraic relation sum_{i<=dx, j<=dw} c_ij x^i w^j = 0 via nullspace over Q
        for dx, dw in [(1, 1), (2, 1), (1, 2), (2, 2), (3, 1), (3, 2), (4, 1), (2, 3), (4, 2)]:
            cols = []
            wp = [Fr(1)] + [Fr(0)] * (M - 1)
            wpows = []
            for j in range(dw + 1): wpows.append(wp); wp = mul(wp, wx)
            for i in range(dx + 1):
                for j in range(dw + 1):
                    col = [Fr(0)] * i + wpows[j][:M - i]
                    cols.append(col)
            nvar = len(cols)
            import sympy
            Mx = sympy.Matrix([[sympy.Rational(cols[c][n].numerator, cols[c][n].denominator) for c in range(nvar)] for n in range(M)])
            ns = Mx.nullspace()
            if ns:
                v = ns[0]; v = v * sympy.lcm([x.q for x in v])
                print('k', k, 'sign', sign, 'relation degree', (dx, dw), ':', list(v)[:12])
                break
