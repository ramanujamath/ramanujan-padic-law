"""The first row of the Frobenius matrix modulo p^4 below degree 4p, from the deformed
Lucas values A_m(v) = r_{mp}(pv) mod (p^4, v^3), m = 1, 2, 3 (Proposition prop:crossp4).

For N = mp + k (0 <= k < p) put P_N(w) = sum_j Phi_{0j}[N] w^j. Checks, against the exact
Frobenius matrix Phi = U(x) Delta U(x^p)^{-1} (cm_line_cfamily.frob_rows), modulo p^4:
 (a) the recursion P_{mp+k}(v) = A_m(v) r_k(p(m+v)) + B_m(v) sigma_k(p(m+v))
                                 - sum_{i=1}^m r_i(v) P_{(m-i)p+k}(i+v)        mod v^3,
     with A_m reduced mod p^4, B_m(v) = r_{mp-1}(pv) reduced mod p^3, r_k and sigma_k (k<p)
     replaced by their Taylor polynomials (r_k to order 3, psi_k to order 2);
 (b) B_m from the recursion B_m = A_{m-1} r_{p-1}(p(m-1+v)) + B_{m-1} sigma_{p-1}(p(m-1+v)), B_1 = r_{p-1}(pv);
 (c) the explicit formulas of the proposition in degrees p..3p-1.
A case is skipped when some A_m has non-p-integral coefficients; (c) is skipped when (L0) fails.
Usage: python3 scripts/crossing_p4.py
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cm_line_cfamily as C, h1_frobenius as H
from fractions import Fraction as Fr

def md(x, M): x = Fr(x); return x.numerator * pow(x.denominator, -1, M) % M
V = 3
def mul(P, Q):
    R = [Fr(0)] * V
    for i in range(V):
        for j in range(V - i): R[i + j] += P[i] * Q[j]
    return R
def inv(P):
    R = [Fr(0)] * V; R[0] = 1 / P[0]
    for k in range(1, V): R[k] = -sum(P[i] * R[k - i] for i in range(1, k + 1)) / P[0]
    return R
def psi_series(a, b, c, p):
    """psi_k(w) mod w^3 for k<p, where sigma_k(w) = w psi_k(w) solves the recurrence with n -> n+w,
    sigma_{-1} = 1, sigma_0 = 0."""
    lin = lambda n0: [Fr(n0), Fr(1), Fr(0)]
    one = [Fr(1), Fr(0), Fr(0)]; w = [Fr(0), Fr(1), Fr(0)]
    cube = mul(mul(lin(1), lin(1)), lin(1))
    psi = [None, [Fr(0)] * 3, mul([Fr(-4 * c) * (4 * x - y) for x, y in zip(mul(w, w), one)], inv(cube))]
    for k in range(2, p):
        n = lin(k); m = lin(k - 1)
        q = mul(m, m); q = [a * q[i] + a * m[i] + (b if i == 0 else 0) for i in range(3)]
        t1 = mul([Fr(2 * (2 * k - 1)), Fr(4), Fr(0)], q)
        s2 = mul(m, m); s2 = [4 * s2[i] - one[i] for i in range(3)]
        t2 = mul([Fr(4 * c), Fr(0), Fr(0)], mul(m, s2))
        rhs = [mul(t1, psi[k])[i] - mul(t2, psi[k - 1])[i] for i in range(3)]
        psi.append(mul(rhs, inv(mul(mul(n, n), n))))
    return [psi[k + 1] for k in range(p)]

def check(a, b, c, p, mmax=3):
    M = (mmax + 1) * p; P4 = p**4
    r = H.r_coeffs(a, b, c, M, 4); rp = H.r_coeffs(a, b, c, M, 3, scale=p)
    try:
        A = {0: [Fr(1), Fr(0), Fr(0)]}
        A.update({m: [Fr(md(x, P4)) for x in rp[m * p]] for m in range(1, mmax + 1)})
    except ValueError:
        return None
    Phi = C.frob_rows(a, b, c, p, M)
    ps = psi_series(a, b, c, p)
    def at(k, m):  # r_k(p(m+v)) mod p^4 and sigma_k(p(m+v)), Taylor polynomials
        w = [Fr(p * m), Fr(p), Fr(0)]; w2 = mul(w, w); w3 = mul(w2, w)
        rk = [r[k][0] * (i == 0) + r[k][1] * w[i] + r[k][2] * w2[i] + r[k][3] * w3[i] for i in range(3)]
        pk = [ps[k][0] * (i == 0) + ps[k][1] * w[i] + ps[k][2] * w2[i] for i in range(3)]
        return rk, mul(w, pk)
    B = {0: [Fr(0)] * 3}; badB = 0
    for m in range(1, mmax + 1):
        rk, sg = at(p - 1, m - 1)
        B[m] = [Fr(md(x, p**3)) for x in [mul(A[m - 1], rk)[i] + mul(B[m - 1], sg)[i] for i in range(3)]]
        badB += sum(md(B[m][i], p**3) != md(rp[m * p - 1][i], p**3) for i in range(3))
    P = {k: [r[k][j] * p**j for j in range(3)] for k in range(p)}
    shift = lambda Q, i: [Q[0] + Q[1] * i + Q[2] * i * i, Q[1] + 2 * Q[2] * i, Q[2]]
    badrec = 0
    for m in range(1, mmax + 1):
        for k in range(p):
            rk, sg = at(k, m)
            S = [mul(A[m], rk)[i] + mul(B[m], sg)[i] for i in range(3)]
            for i in range(1, m + 1):
                T = mul([r[i][j] for j in range(3)], shift(P[(m - i) * p + k], i))
                S = [S[t] - T[t] for t in range(3)]
            P[m * p + k] = [Fr(md(x, P4)) for x in S]
            badrec += sum(md(Phi[0][j][m * p + k], P4) != md(S[j], P4) for j in range(3))
    # (c) explicit formulas in degrees p..3p-1
    v = [r[n][0] for n in range(M)]; F = lambda i, k: r[k][i]
    r1 = [r[1][i] for i in range(3)]
    rho1 = [(rp[p][i] - r1[i]) / p**2 for i in range(3)]
    rho0 = [x / p for x in rp[p - 1]]
    badc = 0
    L0 = all(H.vp(x, p) >= 0 for x in rho1)   # (L0) in the form r_p(pv) = r_1(v) mod (p^2, v^3)
    for k in (range(p) if L0 else []):
        w = [Fr(p), Fr(p), Fr(0)]
        rk = [v[k] + p * F(1, k), p * F(1, k), Fr(0)]
        pk = [ps[k][0] + p * ps[k][1], p * ps[k][1], Fr(0)]
        Y = [mul(rho1, rk)[i] + mul(mul(rho0, [Fr(1), Fr(1), Fr(0)]), pk)[i]
             + p * F(3, k) * mul(r1, [Fr(1), Fr(3), Fr(3)])[i] for i in range(3)]
        badc += sum(md(Phi[0][j][p + k], P4) != md(p * p * Y[j], P4) for j in range(3))
        rhs = (v[2 * p] - v[2]) * (v[k] + 2 * p * F(1, k)) + v[2 * p - 1] * 2 * p * (ps[k][0] + 2 * p * ps[k][1]) \
              - p * p * v[1] * sum(Y) + 8 * p**3 * v[2] * F(3, k)
        badc += md(Phi[0][0][2 * p + k], P4) != md(rhs, P4)
    return badrec, badB, badc, 3 * mmax * p + 3 * mmax + (4 * p if L0 else 0), L0

if __name__ == '__main__':
    TRIPLES = [(7, 2, -8), (10, 3, 9), (11, 3, -1), (12, 4, 32), (9, 3, 27), (17, 6, 72), (1, 0, -16), (2, 1, 1), (6, 2, -16)]
    tot = bad = 0
    for abc in TRIPLES:
        for p in (7, 11, 13):
            if abc[2] % p == 0: continue
            res = check(*abc, p)
            if res is None:
                print(abc, p, 'skipped: some A_m not p-integral'); continue
            print(abc, p, 'mismatches (recursion, B_m, explicit):', res[:3], 'of', res[3],
                  '' if res[4] else '(explicit formulas not applicable: (L0) fails)')
            tot += res[3]; bad += sum(res[:3])
    print('total checks', tot, 'mismatches', bad)
