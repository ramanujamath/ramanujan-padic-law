"""Corrected Dwork congruence for the three non-C anomalous families, through the identities of prove_outside.py:
   F_X(X(t)) = m(t) F_G(W(t)),  G good (hypergeometric, or a good family behind a C-family).
Then  F_X(x) == Lambda_p(x) F_X(x^sigma)  (mod p^3)  with
   Lambda_p = m(t)/m(t^sigma) * Lambda_G(W(t)),   t^sigma = t(x^sigma),  x^sigma = x(q(x)^p),
and Lambda_G = F_{G,p}(w) for a good family, or the corrected factor of Proposition prop:corrected for a C-family.
Checked as power series in x modulo p^K (coefficients below M); compared with the plain truncation F_{X,p}."""
import sys, os, json
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from h1_frobenius_az import r_az

T = sp.symbols('t')

def run(Xfam, Gfam, Xt, Wt, m2, p, M, K=4, Cpull=None):
    """Cpull = (good family, Qc, s) when G is a C-family pulled back from a good family by y = s w/(1+Qc0 w+Qc1 w^2)."""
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
    def sqrt1(A):
        Rt = [1] + [0] * (M - 1); i2 = pow(2, -1, mod)
        for _ in range(10): Rt = [((Rt[n] + mul(A, inv(Rt))[n]) * i2) % mod for n in range(M)]
        return Rt
    def ser(expr):   # rational function of t -> series mod p^K
        s = sp.series(expr, T, 0, M).removeO()
        return [to(sp.Rational(s.coeff(T, n))) for n in range(M)]
    def ratser(expr):  # faster: numerator/denominator polynomials
        num, den = sp.fraction(sp.together(expr))
        pn = sp.Poly(num, T).all_coeffs()[::-1]; pd = sp.Poly(den, T).all_coeffs()[::-1]
        A = [to(sp.Rational(c)) for c in pn] + [0] * M; B = [to(sp.Rational(c)) for c in pd] + [0] * M
        return mul(A[:M], inv(B[:M]))
    # X family: F, mirror map, excellent lift
    rX = r_az(*Xfam, M, 2)
    F0 = [rX[n][0] for n in range(M)]; F1 = [rX[n][1] for n in range(M)]
    def mulF(A, B): return [sum(A[i] * B[j - i] for i in range(j + 1)) for j in range(M)]
    def invF(A):
        R_ = [Fr(0)] * M; R_[0] = 1 / A[0]
        for n in range(1, M): R_[n] = -sum(A[i] * R_[n - i] for i in range(1, n + 1)) / A[0]
        return R_
    ell = mulF(F1, invF(F0)); E_ = [Fr(0)] * M; E_[0] = Fr(1)
    for n in range(1, M): E_[n] = sum(k * ell[k] * E_[n - k] for k in range(1, n + 1)) / n
    q = [0] + [to(c) for c in E_[:M - 1]]
    qp = [1] + [0] * (M - 1)
    for _ in range(p): qp = mul(qp, q)
    xsig = compose(revert(q), qp)
    # t(x), w(x), m(x)
    tx = revert(ratser(Xt)); tsig = compose(tx, xsig)
    Wser = ratser(Wt); wx = compose(Wser, tx)
    msq = ratser(m2); mx = sqrt1(compose(msq, tx)); msig = sqrt1(compose(msq, tsig))
    Lam_t = mul(mx, inv(msig))
    if Cpull is None:
        rG = r_az(*Gfam, M, 1); G = [to(rG[n][0]) for n in range(M)]
        LamG = compose([G[n] if n < p else 0 for n in range(M)], wx)
    else:
        good, Qc, s = Cpull
        # y = wx (C-family coordinate); good coordinate v with y = s v / Q(v): v = y Q(v)/s
        si = pow(s % mod, -1, mod); vx = [0] * M
        for _ in range(M + 2):
            Qv = [((1 if n == 0 else 0) + Qc[0] * vx[n] + Qc[1] * mul(vx, vx)[n]) % mod for n in range(M)]
            new = [(si * c) % mod for c in mul(wx, Qv)]
            if new == vx: break
            vx = new
        wsig = compose(wx, revert(wx)) if False else compose(Wser, tsig)
        vsig = [0] * M
        for _ in range(M + 2):
            Qv = [((1 if n == 0 else 0) + Qc[0] * vsig[n] + Qc[1] * mul(vsig, vsig)[n]) % mod for n in range(M)]
            new = [(si * c) % mod for c in mul(wsig, Qv)]
            if new == vsig: break
            vsig = new
        Qf = lambda V: [((1 if n == 0 else 0) + Qc[0] * V[n] + Qc[1] * mul(V, V)[n]) % mod for n in range(M)]
        rG = r_az(*good, M, 1); G = [to(rG[n][0]) for n in range(M)]
        LamG = mul(sqrt1(mul(Qf(vx), inv(Qf(vsig)))), compose([G[n] if n < p else 0 for n in range(M)], vx))
    Lam = mul(Lam_t, LamG)
    FX = [to(c) for c in F0]; FXsig = compose(FX, xsig); FXp = [FX[n] if n < p else 0 for n in range(M)]
    def level(A):
        for kk in range(1, K + 1):
            if any(d % p ** kk for d in A): return kk - 1
        return K
    d_trunc = [(FX[n] - c) % mod for n, c in enumerate(mul(FXp, FXsig))]
    d_corr = [(FX[n] - c) % mod for n, c in enumerate(mul(Lam, FXsig))]
    return level(d_trunc), level(d_corr)

t = T
CASES = [
    ('Franel4 <- hypergeometric s=1/4', (6, 2, -64, 4), (128, 24, 0, 0), 2 * t * (1 - 6 * t) / (1 + 64 * t ** 2),
     2 * t * (1 - 6 * t) ** 5 / ((1 + 44 * t) ** 4 * (1 + 64 * t ** 2)), (1 + 64 * t ** 2) / (1 + 44 * t) ** 2, None),
    ('Franel4 <- L5 <- (11,5,125,0)', (6, 2, -64, 4), (22, 6, -16, 4), t * (1 - t) / 4, t * (1 - t) ** 2 / (4 * (1 + t) ** 2),
     1 / (1 + t) ** 2, ((11, 5, 125, 0), (-22, 125), -1)),
    ('AZ(14,6,192,-12) <- L9 <- (9,3,-27,0)', (14, 6, 192, -12), (18, 6, 432, -108), t * (1 - t) / 4,
     -t * (1 - t) ** 2 / (4 * (1 - 3 * t) ** 2), 1 / (1 - 3 * t) ** 2, ((9, 3, -27, 0), (-18, -27), -1)),
    ('Cooper7 <- hypergeometric s=1/6', (13, 4, -27, 3), (864, 120, 0, 0), 2 * t * (1 - 13 * t) / (1 + 27 * t ** 2),
     2 * t * (1 - 13 * t) ** 7 / ((1 + 27 * t ** 2) * (1 + 464 * t + 3403 * t ** 2) ** 3),
     (1 + 27 * t ** 2) / (1 + 464 * t + 3403 * t ** 2), None),
]
if __name__ == '__main__':
    res = {}
    for p in (7, 11, 13):
        for name, X, G, Xt, Wt, m2, Cp in CASES:
            if p == 13 and X == (13, 4, -27, 3): continue
            a, b = run(X, G, Xt, Wt, m2, p, 3 * p, Cpull=Cp)
            res[f'{name} p={p}'] = {'truncation': a, 'corrected': b}
            print(f'p={p} {name:40s}: truncation gives mod p^{a};  corrected factor gives mod p^{b}', flush=True)
    os.makedirs('data/anomalous/outside', exist_ok=True)
    json.dump(res, open('data/anomalous/outside/corrected_congruence.json', 'w'), indent=1)
