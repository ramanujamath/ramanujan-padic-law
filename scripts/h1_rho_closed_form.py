"""Closed form for the Frobenius-matrix defect rho_p of the x-families.

rho_p is defined (h1_frobenius.py) by: first row of Phi = (P_p, p G_1, p^2 G_2) + p^2 rho_p (1,3,2) (mod p^3).
Test: rho_p / P_p  (mod p, as power series in x) against Frobenius quotients
   Q_phi(x) = (1/p) [ phi(t(x^p)) / phi(t(x))^p - 1 ]   (mod p)
of phi in {t/x-type: t, 1 - c t^2, 1 - a t + c t^2, 1 + c t^2, 1 - a t}, t = t(x) the inverse of x(t), and their theta-derivatives."""
import sys, os
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h1_frobenius as H

def inverse_series(a, b, c, M, mod):
    """t(x) with x(t(x)) = x, x(t) = t(1-at+ct^2)/(1-ct^2)^2, coefficients mod `mod` (t has integer coefficients)."""
    # Newton-free: solve coefficient by coefficient. x(t) = sum e_k t^k
    e = [0] * M
    # series of (1-ct^2)^{-2}
    inv2 = [0] * M
    for k in range(0, M, 2): inv2[k] = (k // 2 + 1) * c ** (k // 2)
    num = [0, 1, -a, c] + [0] * M
    for k in range(M):
        e[k] = sum(num[i] * inv2[k - i] for i in range(min(k, 3) + 1))
    t = [0] * M; t[1] = 1
    def compose(e, t):   # x(t(x)) mod x^M
        out = [0] * M; tp = [1] + [0] * (M - 1)
        for k in range(1, M):
            tp = [sum(tp[i] * t[j - i] for i in range(j + 1)) % mod for j in range(M)]
            if e[k]: out = [(out[j] + e[k] * tp[j]) % mod for j in range(M)]
        return out
    for n in range(2, M):
        cur = compose(e, t)
        t[n] = (-cur[n]) % mod
    assert compose(e, t)[:M] == [0, 1] + [0] * (M - 2)
    return t

def mul(A, B, M, mod): return [sum(A[i] * B[j - i] for i in range(j + 1)) % mod for j in range(M)]
def powr(A, e, M, mod):
    R = [1] + [0] * (M - 1)
    while e:
        if e & 1: R = mul(R, A, M, mod)
        A = mul(A, A, M, mod); e >>= 1
    return R
def inv(A, M, mod):
    R = [0] * M; i0 = pow(A[0], -1, mod); R[0] = i0
    for n in range(1, M): R[n] = (-sum(A[i] * R[n - i] for i in range(1, n + 1)) * i0) % mod
    return R
def subs_p(A, p, M):
    out = [0] * M
    for n in range(0, (M - 1) // p + 1): out[n * p] = A[n]
    return out

def candidates(a, b, c, p, M):
    mod = p * p
    t = inverse_series(a, b, c, M, mod)
    tp = subs_p(t, p, M)                       # t(x^p)
    one = [1] + [0] * (M - 1)
    def phi(name, T):
        T2 = mul(T, T, M, mod)
        if name == 't/x': return None
        if name == '1-ct2': return [(one[k] - c * T2[k]) % mod for k in range(M)]
        if name == '1-at+ct2': return [(one[k] - a * T[k] + c * T2[k]) % mod for k in range(M)]
        if name == '1+ct2': return [(one[k] + c * T2[k]) % mod for k in range(M)]
        if name == '1-at': return [(one[k] - a * T[k]) % mod for k in range(M)]
    out = {}
    for nm in ['1-ct2', '1-at+ct2', '1+ct2', '1-at']:
        A1 = phi(nm, tp); A0 = powr(phi(nm, t), p, M, mod)
        r = mul(A1, inv(A0, M, mod), M, mod)
        assert r[0] == 1 and all(x % p == 0 for x in r[1:]), nm
        out[nm] = [(x // p) % p for x in r[1:]]; out[nm] = [0] + out[nm]
    # t itself: t(x^p)/t(x)^p = x^p(1+..)/(x^p(1+..)): use t/x
    tx = t[1:] + [0]; txp = subs_p(tx, p, M)
    r = mul(txp, inv(powr(tx, p, M, mod), M, mod), M, mod)
    out['t/x'] = [0] + [(x // p) % p for x in r[1:]]
    return out

if __name__ == '__main__':
    import itertools
    fams = {'6A': (7, 2, -8), 'L8': (12, 4, 32), '(10,3,9)': (10, 3, 9), 'Leg32': (32, 12, 256)}
    for name, abc in fams.items():
        for p in (11, 13):
            M = 4 * p
            Phi, G, F = H.frob(*abc, p, M)
            red = lambda x, k=0: (Fr(x) / p ** k).numerator * pow((Fr(x) / p ** k).denominator, -1, p) % p
            d0 = [red(Phi[0][0][n] - G[0][n], 2) for n in range(M)]
            Pp = [red(G[0][n]) for n in range(M)]
            target = mul(d0, inv(Pp, M, p), M, p)
            cand = candidates(*abc, p, M)
            names = list(cand)
            cols = {}
            for nm in names:
                cols[nm] = cand[nm]
                cols['th ' + nm] = [(n * cand[nm][n]) % p for n in range(M)]
            # solve target = sum alpha_k col_k mod p (least: Gaussian elimination on M equations)
            keys = list(cols)
            rows = [[cols[k][n] for k in keys] + [target[n]] for n in range(M)]
            # gaussian elimination mod p
            m = len(keys); piv = []; R = [r[:] for r in rows]; ri = 0
            for col in range(m):
                pr = next((i for i in range(ri, M) if R[i][col] % p), None)
                if pr is None: continue
                R[ri], R[pr] = R[pr], R[ri]; iv = pow(R[ri][col], -1, p)
                R[ri] = [x * iv % p for x in R[ri]]
                for i in range(M):
                    if i != ri and R[i][col]: f = R[i][col]; R[i] = [(x - f * y) % p for x, y in zip(R[i], R[ri])]
                piv.append(col); ri += 1
            consistent = all(not (all(x == 0 for x in R[i][:m]) and R[i][m]) for i in range(M))
            sol = {keys[c_]: R[i][m] for i, c_ in enumerate(piv)} if consistent else None
            print(name, p, 'consistent:', consistent, ' solution (mod p, centred):',
                  {k: (v if v <= p // 2 else v - p) for k, v in sol.items() if v} if sol else None)
