"""Corrected Dwork congruence for the Hadamard products (C-families):
     F_C(x) == Lambda_p(x) F_C(x^sigma)   (mod p^3),   Lambda_p = sqrt(Q(w)/Q(w^sigma)) F_good,p(w),
with x = s w/Q(w) (prove_pullbacks.py), x^sigma = x(q(x)^p) the excellent lift, w^sigma = w(x^sigma).
Checked as power series in x (coefficients below M)."""
import sys, os
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h1_frobenius as H
from h1_frobenius_az import r_az

def run(abc, abcd, Qc, s, p, M, K=4):
    mod = p ** K
    def to(x): x = Fr(x); return x.numerator * pow(x.denominator, -1, mod) % mod
    def mul(A, B): return [sum(A[i] * B[j - i] for i in range(j + 1)) % mod for j in range(M)]
    def inv(A):
        R_ = [0] * M; i0 = pow(A[0], -1, mod); R_[0] = i0
        for n in range(1, M): R_[n] = (-sum(A[i] * R_[n - i] for i in range(1, n + 1)) * i0) % mod
        return R_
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
    def sqrt1(A):   # sqrt of series with A[0]=1, p odd
        Rt = [1] + [0] * (M - 1)
        i2 = pow(2, -1, mod)
        for _ in range(8):
            Rt = [((Rt[n] + mul(A, inv(Rt))[n]) * i2) % mod for n in range(M)]
        return Rt
    rC = H.r_coeffs(*abc, M, 2)
    F0 = [rC[n][0] for n in range(M)]; F1 = [rC[n][1] for n in range(M)]
    def mulF(A, B): return [sum(A[i] * B[j - i] for i in range(j + 1)) for j in range(M)]
    def invF(A):
        R_ = [Fr(0)] * M; R_[0] = 1 / A[0]
        for n in range(1, M): R_[n] = -sum(A[i] * R_[n - i] for i in range(1, n + 1)) / A[0]
        return R_
    ell = mulF(F1, invF(F0))
    E_ = [Fr(0)] * M; E_[0] = Fr(1)
    for n in range(1, M): E_[n] = sum(k * ell[k] * E_[n - k] for k in range(1, n + 1)) / n
    q = [0] + [to(c) for c in E_[:M - 1]]
    xq = revert(q)
    qp = [1] + [0] * (M - 1)
    for _ in range(p): qp = mul(qp, q)
    xsig = compose(xq, qp)
    # w(x): x = s w / Q(w), Q = 1 + Qc[0] w + Qc[1] w^2  ->  w = s x Q(w)
    wx = [0] * M
    for _ in range(M + 2):
        Qw = [(1 if n == 0 else 0) + Qc[0] * wx[n] + Qc[1] * mul(wx, wx)[n] for n in range(M)]
        new = mul([0, s % mod] + [0] * (M - 2), Qw)
        if new == wx: break
        wx = new
    wsig = compose(wx, xsig)
    Qf = lambda W: [((1 if n == 0 else 0) + Qc[0] * W[n] + Qc[1] * mul(W, W)[n]) % mod for n in range(M)]
    ratio = mul(Qf(wx), inv(Qf(wsig)))
    rG = r_az(*abcd, M, 1)
    G = [to(rG[n][0]) for n in range(M)]
    Gp = [G[n] if n < p else 0 for n in range(M)]
    Lam = mul(sqrt1(ratio), compose(Gp, wx))
    FC = [to(c) for c in F0]
    FCsig = compose(FC, xsig)
    FCp = [FC[n] if n < p else 0 for n in range(M)]
    def level(A):
        for kk in range(1, K + 1):
            if any(d % p ** kk for d in A): return kk - 1
        return K
    d_trunc = [(FC[n] - x) % mod for n, x in enumerate(mul(FCp, FCsig))]
    d_corr = [(FC[n] - x) % mod for n, x in enumerate(mul(Lam, FCsig))]
    return level(d_trunc), level(d_corr)

if __name__ == '__main__':
    pairs = [('6A <- Apery', (7, 2, -8), (17, 5, 1, 0), (-2, 1), 1), ('L8 <- (12,4,16,0)', (12, 4, 32), (12, 4, 16, 0), (8, 16), 1),
             ('(17,6,72) <- Domb', (17, 6, 72), (10, 4, 64, 0), (16, 64), 1), ('L5 <- (11,5,125,0)', (11, 3, -1), (11, 5, 125, 0), (-22, 125), -1),
             ('L9 <- (9,3,-27,0)', (9, 3, 27), (9, 3, -27, 0), (-18, -27), -1), ('Leg32 <- (16,8,256,0)', (32, 12, 256), (16, 8, 256, 0), (32, 256), 1),
             ('(10,3,9) <- Apery', (10, 3, 9), (17, 5, 1, 0), (2, 1), 1)]
    for p in (7, 11):
        for name, abc, abcd, Qc, s in pairs:
            a, b = run(abc, abcd, Qc, s, p, 3 * p)
            print(f'p={p} {name:24s}: truncation F_C,p gives mod p^{a};  corrected factor Lambda_p gives mod p^{b}', flush=True)
