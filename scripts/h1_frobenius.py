"""H1 exploration: Dwork's Frobenius matrix for L3 (coefficients v_n = C(2n,n) u_n) on the x-line.

Deformation: r_0 = 1, r_{-1} = r_{-2} = 0,
  (n+v)^3 r_n = 2(2(n+v)-1)(a(n+v-1)^2 + a(n+v-1) + b) r_{n-1} - 4c(n+v-1)(4(n+v-1)^2 - 1) r_{n-2},
so G(v,x) = sum r_n(v) x^n satisfies D_v G = v^3.  F_i = [v^i] G,  Y_j = sum_{i<=j} log^{j-i}/(j-i)! F_i,
U(x) = (columns (Y_j, theta Y_j, theta^2 Y_j) with log x := 0),  Phi(x) = U(x) Delta U(x^p)^{-1},  Delta = diag(1,p,p^2).
G_j := truncation sum_{n<p} [v^j] r_n(p v) x^n  (so G_0 = P_p).
We compute everything exactly over Q as power series to degree M and report p-adic valuations of
   Phi_00 - P_p,   Phi_01 - p G_1,   Phi_02 - p^2 G_2   (as power series, all coefficients < M)."""
import sys, os
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

def vp(x, p):
    x = Fr(x)
    if x == 0: return 99
    n, d, k = x.numerator, x.denominator, 0
    while n % p == 0: n //= p; k += 1
    while d % p == 0: d //= p; k -= 1
    return k

def series_mul(A, B, M):
    C = [Fr(0)] * M
    for i, a in enumerate(A):
        if a == 0: continue
        for j in range(M - i): C[i + j] += a * B[j]
    return C

def vser(K):  # power series in v truncated to degree K: list of Fractions
    return K

def r_coeffs(a, b, c, M, K=4, scale=1):
    """r_n(scale*v) as truncated power series in v (degree < K), n < M. scale = p for the truncations."""
    def mulv(P, Q):
        R = [Fr(0)] * K
        for i in range(K):
            for j in range(K - i): R[i + j] += P[i] * Q[j]
        return R
    def invv(P):
        # 1/P for P[0] != 0
        R = [Fr(0)] * K; R[0] = 1 / P[0]
        for k in range(1, K):
            R[k] = -sum(P[i] * R[k - i] for i in range(1, k + 1)) / P[0]
        return R
    def lin(n0):  # n0 + scale*v
        P = [Fr(0)] * K; P[0] = Fr(n0);
        if K > 1: P[1] = Fr(scale)
        return P
    r = [[Fr(1)] + [Fr(0)] * (K - 1)]
    rm1 = [Fr(0)] * K
    for n in range(1, M):
        w = lin(n); w1 = lin(n - 1)
        A1 = mulv(mulv([2 * x for x in mulv(lin(2 * n - 1), [Fr(1)] + [Fr(0)] * (K - 1))] if False else [2 * x for x in [Fr(2 * n - 1)] + [Fr(2 * scale)] + [Fr(0)] * (K - 2)],
                  [a * x for x in mulv(w1, w1)]), [Fr(1)] + [Fr(0)] * (K - 1))
        # a(n+v-1)^2 + a(n+v-1) + b
        q = [a * x for x in mulv(w1, w1)]
        q = [q[i] + a * w1[i] for i in range(K)]; q[0] += b
        t1 = mulv([Fr(2 * (2 * n - 1)), Fr(4 * scale)] + [Fr(0)] * (K - 2), q)
        prev = r[n - 1]; prev2 = r[n - 2] if n >= 2 else [Fr(0)] * K
        # 4c(n+v-1)(4(n+v-1)^2 - 1)
        s2 = mulv(w1, w1); s2 = [4 * x for x in s2]; s2[0] -= 1
        t2 = [4 * c * x for x in mulv(w1, s2)]
        rhs = [mulv(t1, prev)[i] - mulv(t2, prev2)[i] for i in range(K)]
        cube = mulv(mulv(w, w), w)
        r.append(mulv(rhs, invv(cube)))
    return r

def frob(a, b, c, p, M):
    K = 4
    r = r_coeffs(a, b, c, M, K)
    F = [[r[n][i] for n in range(M)] for i in range(K)]          # F_i coefficients
    def theta(S): return [n * S[n] for n in range(len(S))]
    # with log x := 0: Y_j has the log-terms; U(x) columns: y_j = (Y_j, theta Y_j, theta^2 Y_j) evaluated at log=0,
    # where theta acts on log x as 1: theta Y_j = sum (theta F_i) log^{j-i}/.. + Y_{j-1}
    # so at log = 0: Y_j -> F_j, theta Y_j -> theta F_j + F_{j-1}, theta^2 Y_j -> theta^2 F_j + 2 theta F_{j-1} + F_{j-2}
    Z = [Fr(0)] * M
    def Fi(i): return F[i] if i >= 0 else Z
    U = [[None] * 3 for _ in range(3)]
    for j in range(3):
        U[0][j] = Fi(j)
        U[1][j] = [theta(Fi(j))[n] + Fi(j - 1)[n] for n in range(M)]
        U[2][j] = [theta(theta(Fi(j)))[n] + 2 * theta(Fi(j - 1))[n] + Fi(j - 2)[n] for n in range(M)]
    # U(x^p)
    def sub_p(S):
        out = [Fr(0)] * M
        for n in range(0, (M - 1) // p + 1): out[n * p] = S[n]
        return out
    Up = [[sub_p(U[i][j]) for j in range(3)] for i in range(3)]
    # inverse of Up as power series matrix: Up = I + N, inverse = sum (-N)^k
    I = [[[Fr(1 if (i == j and n == 0) else 0) for n in range(M)] for j in range(3)] for i in range(3)]
    def matmul(X, Y):
        return [[[sum(v) for v in zip(*[series_mul(X[i][k], Y[k][j], M) for k in range(3)])] for j in range(3)] for i in range(3)]
    Nn = [[[Up[i][j][n] - I[i][j][n] for n in range(M)] for j in range(3)] for i in range(3)]
    inv = I; term = I
    for k in range(1, M // p + 2):
        term = matmul(term, [[[-x for x in Nn[i][j]] for j in range(3)] for i in range(3)])
        inv = [[[inv[i][j][n] + term[i][j][n] for n in range(M)] for j in range(3)] for i in range(3)]
    Delta = [1, p, p * p]
    UD = [[[U[i][j][n] * Delta[j] for n in range(M)] for j in range(3)] for i in range(3)]
    Phi = matmul(UD, inv)
    # truncations
    rp = r_coeffs(a, b, c, p, K, scale=p)
    G = [[rp[n][i] if n < p else Fr(0) for n in range(M)] for i in range(K)]
    return Phi, G, F

if __name__ == '__main__':
    fams = {'6A': (7, 2, -8), '(10,3,9)': (10, 3, 9), 'L8': (12, 4, 32), 'Leg32': (32, 12, 256)}
    for name, (a, b, c) in fams.items():
        for p in (7, 11):
            M = 3 * p + 1
            Phi, G, F = frob(a, b, c, p, M)
            d0 = [Phi[0][0][n] - G[0][n] for n in range(M)]
            d1 = [Phi[0][1][n] - G[1][n] for n in range(M)]
            d2 = [Phi[0][2][n] - G[2][n] for n in range(M)]
            print(name, p, 'min v_p over coeffs:  Phi00-P_p', min(vp(x, p) for x in d0),
                  ' Phi01-pG1', min(vp(x, p) for x in d1), ' Phi02-p^2G2', min(vp(x, p) for x in d2),
                  ' | v_p(Phi_0j) min:', [min(vp(x, p) for x in Phi[0][j]) for j in range(3)])
