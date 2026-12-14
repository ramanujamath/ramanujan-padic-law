"""delta(x) = (1/p) log( q(x^p) / q(x)^p )  mod p, q(x) = x exp(F1/F0) the mirror map of the x-family.
Compare hypergeometric x-families (no anomaly) with the C(2n,n)u_n families (anomalous)."""
import sys, os
from fractions import Fraction as Fr
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h1_frobenius as H

def mirror_delta(coeffs_r, p, M):
    # coeffs_r: function giving r_n(v) series [r0,r1] (v-degree <2) for n < M
    mod = p ** 3
    F0 = [coeffs_r[n][0] for n in range(M)]; F1 = [coeffs_r[n][1] for n in range(M)]
    def tomod(x): x = Fr(x); return x.numerator * pow(x.denominator, -1, mod) % mod
    F0 = [tomod(x) for x in F0]; F1 = [tomod(x) for x in F1]
    def mul(A, B): return [sum(A[i] * B[j - i] for i in range(j + 1)) % mod for j in range(M)]
    def inv(A):
        R = [0] * M; i0 = pow(A[0], -1, mod); R[0] = i0
        for n in range(1, M): R[n] = (-sum(A[i] * R[n - i] for i in range(1, n + 1)) * i0) % mod
        return R
    L = mul(F1, inv(F0))          # log(q/x), no constant term
    # exp(L): integer coefficients expected
    E = [0] * M; E[0] = 1
    # E' = L' E  (theta form): n E_n = sum_k k L_k E_{n-k}
    for n in range(1, M):
        s = sum(k * L[k] * E[n - k] for k in range(1, n + 1)) % mod
        E[n] = s * pow(n, -1, mod) % mod if n % p else None
        if E[n] is None: return None
    return E

def delta_modp(Qx, p, M):
    # q(x) = x * Qx(x);  q(x^p)/q(x)^p = Qx(x^p) / Qx(x)^p
    mod = p * p
    Q = [x % mod for x in Qx]
    def mul(A, B): return [sum(A[i] * B[j - i] for i in range(j + 1)) % mod for j in range(M)]
    def inv(A):
        R = [0] * M; i0 = pow(A[0], -1, mod); R[0] = i0
        for n in range(1, M): R[n] = (-sum(A[i] * R[n - i] for i in range(1, n + 1)) * i0) % mod
        return R
    Qp = [0] * M
    for n in range(0, (M - 1) // p + 1): Qp[n * p] = Q[n]
    P = [1] + [0] * (M - 1)
    for _ in range(p): P = mul(P, Q)
    R = mul(Qp, inv(P))
    assert R[0] == 1 and all(x % p == 0 for x in R[1:])
    return [(x // p) % p for x in R]

if __name__ == '__main__':
    for p in (7, 11):
        M = 3 * p   # need exp coefficients only below p for exactness mod p^3 with division by n; restrict
        Mq = p      # exp(L) computed exactly only for n < p (division by n); use direct integer mirror map instead
    # integer mirror maps via exact rationals
    def mirror_exact(r, M):
        F0 = [r[n][0] for n in range(M)]; F1 = [r[n][1] for n in range(M)]
        def mul(A, B): return [sum(A[i] * B[j - i] for i in range(j + 1)) for j in range(M)]
        def inv(A):
            R = [Fr(0)] * M; R[0] = 1 / A[0]
            for n in range(1, M): R[n] = -sum(A[i] * R[n - i] for i in range(1, n + 1)) / A[0]
            return R
        L = mul(F1, inv(F0))
        E = [Fr(0)] * M; E[0] = Fr(1)
        for n in range(1, M): E[n] = sum(k * L[k] * E[n - k] for k in range(1, n + 1)) / n
        assert all(e.denominator == 1 for e in E), 'mirror map not integral'
        return [int(e) for e in E]
    fams = {'toy(2,1,1)': (2, 1, 1), '6A': (7, 2, -8), 'L8': (12, 4, 32), '(10,3,9)': (10, 3, 9)}
    for p in (7, 11):
        M = 3 * p
        for name, abc in fams.items():
            r = H.r_coeffs(*abc, M, 2)
            Q = mirror_exact(r, M)
            d = delta_modp(Q, p, M)
            print(name, p, 'delta mod p == 0:', all(x == 0 for x in d), ' first nonzero deg:', next((n for n in range(M) if d[n]), None))
        # hypergeometric s=2: C(2n,n)^3 x^n : r_n(v) = prod (2v+j)^3 / prod (v+j)^6  -> compute via recurrence (n+v)^3 r_n = 8 (n+v-1/2)^3 r_{n-1}
        def hyp_r(M, kk):
            K = 2; out = []
            cur = [Fr(1), Fr(0)]
            out.append(cur[:])
            for n in range(1, M):
                # ratio  8(n+v-1/2)^3/(n+v)^3 to first order in v
                a0 = Fr(64) * Fr(2 * n - 1, 2) ** 3 / Fr(n) ** 3
                a1 = a0 * 3 * (Fr(1) / Fr(2 * n - 1, 2) - Fr(1, n))
                if kk == 3:
                    a0 = Fr(27) * Fr(3 * n - 1, 3) * Fr(3 * n - 2, 3) * Fr(2 * n - 1, 2) / Fr(n) ** 3
                    a1 = a0 * (Fr(3, 3 * n - 1) + Fr(3, 3 * n - 2) + Fr(2, 2 * n - 1) - Fr(3, n))
                cur = [cur[0] * a0, cur[0] * a1 + cur[1] * a0]
                out.append(cur[:])
            return out
        for kk, nm in ((2, "hyp C(2n,n)^3"),):
            Q = mirror_exact(hyp_r(M, kk), M)
            d = delta_modp(Q, p, M)
            print(nm, p, 'delta mod p == 0:', all(x == 0 for x in d), ' first nonzero deg:', next((n for n in range(M) if d[n]), None))
