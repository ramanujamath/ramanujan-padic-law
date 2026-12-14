"""G3 test at the level of power series (no CM point): is the Frobenius-matrix defect rho_p of the 6A x-family
expressible through the excellent-lift Frobenius quotient of the pull-back multiplier sqrt(Q(w)) = 1 - w?

Ingredients (all as power series in x, mod p):
  q(x)     mirror map of the x-family (integral);  x(q) its inverse
  w(x)     from x = w/(1-w)^2  (6A <- Apery)
  w^sig(x) = w(x(q(x)^p))      excellent lift of w (Beukers)
  E(x)     = (1/p) [ (1 - w^sig) / (1 - w)^p - 1 ]   mod p
  delta(x) = (1/p) [ q(x^p) / q(x)^p - 1 ]            mod p   (lift x -> x^p versus excellent lift)
Fit rho_p / P_p in the span of {E, theta E, delta, theta delta, delta^2, E*delta, E^2} (and P'/P multiples)."""
import sys, os
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h1_frobenius as H
from h1_rho_fit2 import solve_modp

def run(p, M):
    mod = p ** 3
    def to(x): x = Fr(x); return x.numerator * pow(x.denominator, -1, mod) % mod
    def mul(A, B): return [sum(A[i] * B[j - i] for i in range(j + 1)) % mod for j in range(M)]
    def inv(A):
        R = [0] * M; i0 = pow(A[0], -1, mod); R[0] = i0
        for n in range(1, M): R[n] = (-sum(A[i] * R[n - i] for i in range(1, n + 1)) * i0) % mod
        return R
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
    def subs_p(A):
        out = [0] * M
        for n in range(0, (M - 1) // p + 1): out[n * p] = A[n]
        return out
    # mirror map of x-family (exact rationals then reduce)
    r = H.r_coeffs(7, 2, -8, M, 2)
    F0 = [r[n][0] for n in range(M)]; F1 = [r[n][1] for n in range(M)]
    def mulF(A, B): return [sum(A[i] * B[j - i] for i in range(j + 1)) for j in range(M)]
    def invF(A):
        R_ = [Fr(0)] * M; R_[0] = 1 / A[0]
        for n in range(1, M): R_[n] = -sum(A[i] * R_[n - i] for i in range(1, n + 1)) / A[0]
        return R_
    ell = mulF(F1, invF(F0))
    E_ = [Fr(0)] * M; E_[0] = Fr(1)
    for n in range(1, M): E_[n] = sum(k * ell[k] * E_[n - k] for k in range(1, n + 1)) / n
    q = [0] + [to(c) for c in E_[:M - 1]]                 # q(x) = x exp(ell)
    xq = revert(q)                                        # x(q)
    # w(x): x = w/(1-w)^2  ->  w = x(1-w)^2 ; iterate
    wx = [0] * M
    for _ in range(M + 2):
        one_m = [(1 if n == 0 else 0) - wx[n] for n in range(M)]
        new = mul([0, 1] + [0] * (M - 2), mul(one_m, one_m))
        if new == wx: break
        wx = new
    qp = [0] * M; t = [1] + [0] * (M - 1)
    for _ in range(p): t = mul(t, q)                      # q(x)^p
    x_of_qp = compose(xq, t)                              # x(q(x)^p)
    wsig = compose(wx, x_of_qp)                           # w^sigma(x)
    one = [1] + [0] * (M - 1)
    num = [(one[n] - wsig[n]) % mod for n in range(M)]
    den = [1] + [0] * (M - 1); om = [(one[n] - wx[n]) % mod for n in range(M)]
    for _ in range(p): den = mul(den, om)
    ratio = mul(num, inv(den))
    assert ratio[0] == 1 and all(c % p == 0 for c in ratio[1:])
    E = [0] + [(c // p) % p for c in ratio[1:]]
    qxp = subs_p(q[1:] + [0]); qq = [1] + [0] * (M - 1)
    qx = q[1:] + [0]
    for _ in range(p): qq = mul(qq, qx)
    rd = mul(qxp, inv(qq)); assert rd[0] == 1
    delta = [0] + [(c // p) % p for c in rd[1:]]
    # defect rho_p
    Phi, G, F = H.frob(7, 2, -8, p, M)
    red = lambda x, k=0: (Fr(x) / p ** k).numerator * pow((Fr(x) / p ** k).denominator, -1, p) % p
    rho = [red(Phi[0][0][n] - G[0][n], 2) for n in range(M)]
    P = [red(G[0][n]) for n in range(M)]
    def mp_(A, B): return [sum(A[i] * B[j - i] for i in range(j + 1)) % p for j in range(M)]
    def invp(A):
        R_ = [0] * M; i0 = pow(A[0], -1, p); R_[0] = i0
        for n in range(1, M): R_[n] = (-sum(A[i] * R_[n - i] for i in range(1, n + 1)) * i0) % p
        return R_
    target = mp_(rho, invp(P))
    th = lambda A: [(n * A[n]) % p for n in range(M)]
    Em = [c % p for c in E]; dm = [c % p for c in delta]
    cols = {'E': Em, 'thE': th(Em), 'th2E': th(th(Em)), 'd': dm, 'thd': th(dm), 'th2d': th(th(dm)), 'd^2': mp_(dm, dm),
            'E*d': mp_(Em, dm), 'E^2': mp_(Em, Em), 'thP/P*E': mp_(mp_(th(P), invp(P)), Em), 'thP/P*d': mp_(mp_(th(P), invp(P)), dm)}
    return solve_modp(cols, target, p), {k: v[:3 * p] for k, v in cols.items()}

if __name__ == '__main__':
    for p in (13, 17):
        (sol, rank), _ = run(p, 4 * p)
        print(p, 'rank', rank, 'fit:', None if sol is None else {k: (v if v <= p // 2 else v - p) for k, v in sol.items()})
