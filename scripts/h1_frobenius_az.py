"""Frobenius matrix test for Almkvist-Zudilin type families (a,b,c,d):
(n+1)^3 u_{n+1} = (2n+1)(a n^2 + a n + b) u_n - n(c n^2 + d) u_{n-1}.  Same construction as h1_frobenius.py."""
import sys, os
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h1_frobenius as H

def r_az(a, b, c, d, M, K=4, scale=1):
    def mulv(P, Q):
        R = [Fr(0)] * K
        for i in range(K):
            for j in range(K - i): R[i + j] += P[i] * Q[j]
        return R
    def invv(P):
        R = [Fr(0)] * K; R[0] = 1 / P[0]
        for k in range(1, K): R[k] = -sum(P[i] * R[k - i] for i in range(1, k + 1)) / P[0]
        return R
    lin = lambda n0: [Fr(n0), Fr(scale)] + [Fr(0)] * (K - 2)
    r = [[Fr(1)] + [Fr(0)] * (K - 1)]
    for n in range(1, M):
        w = lin(n); w1 = lin(n - 1)
        q = mulv(w1, w1); q = [a * q[i] + a * w1[i] for i in range(K)]; q[0] += b
        t1 = mulv([Fr(2 * n - 1), Fr(2 * scale)] + [Fr(0)] * (K - 2), q)
        s = mulv(w1, w1); s = [c * x for x in s]; s[0] += d
        t2 = mulv(w1, s)
        prev = r[n - 1]; prev2 = r[n - 2] if n >= 2 else [Fr(0)] * K
        rhs = [mulv(t1, prev)[i] - mulv(t2, prev2)[i] for i in range(K)]
        r.append(mulv(rhs, invv(mulv(mulv(w, w), w))))
    return r

def frob_az(abcd, p, M):
    orig = H.r_coeffs
    try:
        H.r_coeffs = lambda a_, b_, c_, M_, K=4, scale=1: r_az(*abcd, M_, K, scale)
        return H.frob(0, 0, 0, p, M)
    finally:
        H.r_coeffs = orig

if __name__ == '__main__':
    for name, abcd in [('Apery zeta(3)', (17, 5, 1, 0)), ('Domb', (10, 4, 64, 0)), ('AZ (12,4,16,0)', (12, 4, 16, 0)),
                       ('AZ(14,6,192,-12) [anomalous]', (14, 6, 192, -12))]:
        for p in (7, 11, 13):
            M = 3 * p
            Phi, G, F = frob_az(abcd, p, M)
            dmin = [min(H.vp(Phi[0][j][n] - G[j][n], p) for n in range(M)) for j in range(3)]
            print(f'{name:30s} p={p}: min v_p of first-row defect {dmin}')
