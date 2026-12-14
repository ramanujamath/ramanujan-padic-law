"""Numerical check of Beukers' congruence  F(t) == F_p(t) F(t^sigma)  (excellent lift t^sigma = t(q(t)^p))
as power series in t (coefficients below M), reporting the largest k with agreement mod p^k.
Good families: AZ (a,b,c,d) with d = 0.  C-families: C(2n,n) x Zagier (a,b,c)."""
import sys, os
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h1_frobenius as H
from h1_frobenius_az import r_az

def check(r, p, M, K=4):
    mod = p ** K
    def to(x): x = Fr(x); return x.numerator * pow(x.denominator, -1, mod) % mod
    def mul(A, B): return [sum(A[i] * B[j - i] for i in range(j + 1)) % mod for j in range(M)]
    def compose(A, B):
        out = [0] * M
        for k in range(M - 1, -1, -1):
            out = mul(out, B); out[0] = (out[0] + A[k]) % mod
        return out
    def revert(A):
        a1 = pow(A[1], -1, mod); Rv = [0, a1] + [0] * (M - 2)
        for _ in range(M + 2):
            AR = compose(A, Rv)
            new = [(((1 if n == 1 else 0) - (AR[n] - A[1] * Rv[n])) * a1) % mod for n in range(M)]
            if new == Rv: break
            Rv = new
        return Rv
    F0 = [r[n][0] for n in range(M)]; F1 = [r[n][1] for n in range(M)]
    def mulF(A, B): return [sum(A[i] * B[j - i] for i in range(j + 1)) for j in range(M)]
    def invF(A):
        R_ = [Fr(0)] * M; R_[0] = 1 / A[0]
        for n in range(1, M): R_[n] = -sum(A[i] * R_[n - i] for i in range(1, n + 1)) / A[0]
        return R_
    ell = mulF(F1, invF(F0))
    E_ = [Fr(0)] * M; E_[0] = Fr(1)
    for n in range(1, M): E_[n] = sum(k * ell[k] * E_[n - k] for k in range(1, n + 1)) / n
    q = [0] + [to(c) for c in E_[:M - 1]]
    tq = revert(q)
    qp = [1] + [0] * (M - 1)
    for _ in range(p): qp = mul(qp, q)
    tsig = compose(tq, qp)
    F = [to(c) for c in F0]
    Fp = [F[n] if n < p else 0 for n in range(M)]
    Fsig = compose(F, tsig)
    diff = [(F[n] - x) % mod for n, x in enumerate(mul(Fp, Fsig))]
    k = K
    for kk in range(1, K + 1):
        if any(d % p ** kk for d in diff): k = kk - 1; break
    return k

if __name__ == '__main__':
    good = {'Apery': (17, 5, 1, 0), 'Domb': (10, 4, 64, 0), '(12,4,16,0)': (12, 4, 16, 0), '(16,8,256,0)': (16, 8, 256, 0),
            '(7,3,81,0)': (7, 3, 81, 0), '(9,3,-27,0)': (9, 3, -27, 0), '(11,5,125,0)': (11, 5, 125, 0)}
    bad = {'6A': (7, 2, -8), '(10,3,9)': (10, 3, 9), 'L5': (11, 3, -1), 'L8': (12, 4, 32), '(17,6,72)': (17, 6, 72),
           'L9': (9, 3, 27), 'Leg32': (32, 12, 256), 'Leg54': (54, 21, 729)}
    for p in (7, 11):
        M = 3 * p
        for n, abcd in good.items():
            print(f'p={p} good {n:14s}: congruence holds mod p^{check(r_az(*abcd, M, 2), p, M)}', flush=True)
        for n, abc in bad.items():
            print(f'p={p} C    {n:14s}: congruence holds mod p^{check(H.r_coeffs(*abc, M, 2), p, M)}', flush=True)
