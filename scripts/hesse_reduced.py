"""Reduced search for the Hesse sections at d = 8k + 3 (notes, Subsection 14.6, "the divisor of D").

Setting.  Shape (2k+1, k+1) with the shared factor:  P = s P1 = E(t) + s M(t),  E = t E1,  R = -t R1(W),
t = s^2, W = w0 - t, R1 monic of degree k in W, M monic of degree k.  The Hesse equation
P^3 + P~^3 + W R P P~ = R^3 becomes, after dividing by t^2,

        M^2 * D = t * Phi,     D := 6 E1 + W R1,     Phi := W R1 E1^2 - 2 E1^3 - R1^3.           (*)

Reducing Phi modulo D (6 E1 = -W R1 mod D) gives Phi = R1^3 (W^3 - 27)/27 mod D, hence

        D  divides  t * R1^3 * (W^3 - 27).                                                     (**)

So D = c * t^eps * F_e(W) * G(W)^3 with F_e one of 1, W - 3, W^2 + 3W + 9, W^3 - 27 (the I_1 fibres) and
G | R1 (cube factor; observed at d = 27: D = -t (W + 7a)^3).  Observed: eps = 1, e = k mod 3, deg G = (k - e)/3
(d = 11, 19, 27).  Then E1 = (D - W R1)/6 and M = sqrt(t Phi / D) are DETERMINED by R1, so the unknowns
are only R1 = G * R2 (k coefficients) instead of 3k.  Residuals: the t^k coefficient of D - W R1 (so that
deg E1 <= k - 1), the leading coefficient of t Phi / D (= 1), and the k low coefficients of
t Phi / D - M^2 (perfect square).  Levenberg-Marquardt from random starts, in mpmath.

Usage:  python3 hesse_reduced.py d [tries] [eps e g]      (default variant from the pattern)
"""
import json, os, sys, time
import mpmath as mp

here = os.path.dirname(os.path.abspath(__file__))
J = {11: -32768, 19: -884736, 27: -12288000, 43: -884736000, 67: -147197952000, 163: -262537412640768000}


def w0_of(d):
    j = mp.mpf(J[d])
    return -mp.cbrt(-j / 64) if j < 0 else mp.cbrt(j / 64)


# ---- polynomial helpers (lists of mpf/mpc, low -> high, in t) ----
def pmul(a, b):
    c = [mp.mpf(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0: continue
        for j, y in enumerate(b): c[i + j] += x * y
    return c


def padd(a, b, sb=1):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + sb * (b[i] if i < len(b) else 0) for i in range(n)]


def pscale(a, c): return [c * x for x in a]


def ppow(a, n):
    r = [mp.mpf(1)]
    for _ in range(n): r = pmul(r, a)
    return r


def pdivmod(a, b):
    a = list(a); q = [mp.mpf(0)] * max(1, len(a) - len(b) + 1)
    db = len(b) - 1
    for i in range(len(a) - 1, db - 1, -1):
        c = a[i] / b[db]; q[i - db] = c
        for j in range(db + 1): a[i - db + j] -= c * b[j]
    return q, a[:db]


def in_W(coeffs, w0):
    """polynomial sum_i coeffs[i] W^i, W = w0 - t, as a t-polynomial."""
    W = [w0, mp.mpf(-1)]; out = [mp.mpf(0)]; Wp = [mp.mpf(1)]
    for c in coeffs:
        out = padd(out, pscale(Wp, c)); Wp = pmul(Wp, W)
    return out


FE = {0: [1], 1: [-3, 1], 2: [9, 3, 1], 3: [-27, 0, 0, 1]}          # factors of W^3 - 27, in W


def build(v, k, w0, eps, e, g):
    """v = (G coefficients g, R2 coefficients k-g), monic in W.  Returns (residuals, E1, M, R1) in t."""
    Gc = list(v[:g]) + [mp.mpf(1)]; R2c = list(v[g:]) + [mp.mpf(1)]
    G = in_W(Gc, w0); R2 = in_W(R2c, w0); R1 = pmul(G, R2)
    W = [w0, mp.mpf(-1)]
    WR1 = pmul(W, R1)
    B = pmul([mp.mpf(0), mp.mpf(1)] if eps else [mp.mpf(1)], in_W([mp.mpf(x) for x in FE[e]], w0))
    D0 = pmul(B, ppow(G, 3))
    # match degree k+1 leading coefficients
    while len(D0) > 1 and D0[-1] == 0: D0 = D0[:-1]
    c = WR1[k + 1] / D0[k + 1]
    D = pscale(D0, c)
    diff = padd(D, WR1, -1)
    res = [diff[k]]                                     # t^k coefficient must vanish
    E1 = [x / 6 for x in diff[:k]]                      # degree <= k-1
    Phi = padd(padd(pmul(WR1, pmul(E1, E1)), pscale(ppow(E1, 3), -2)), ppow(R1, 3), -1)
    tPhi = [mp.mpf(0)] + Phi
    Q, rem = pdivmod(tPhi, D)
    Q = Q[:2 * k + 1] + [mp.mpf(0)] * max(0, 2 * k + 1 - len(Q))
    res.append(Q[2 * k] - 1)                            # M monic
    # polynomial part of sqrt(Q) at infinity
    M = [mp.mpf(0)] * (k + 1); M[k] = mp.mpf(1)
    for i in range(k - 1, -1, -1):
        acc = sum(M[j] * M[k + i - j] for j in range(i + 1, k))
        M[i] = (Q[k + i] - acc) / (2 * M[k])
    M2 = pmul(M, M)
    res += [Q[j] - M2[j] for j in range(k)]
    res += [r for r in rem]                             # zero by construction (numerical check)
    return res, E1, M, R1, c


def scaled_residual(v, k, w0, var):
    """Unknowns: the k roots of R1 in W, normalized by |w0| (real; observed in (w0, 0)); the first g are
    the roots of G.  Residuals are made relative to the size of the terms they compare."""
    L = abs(w0)
    eps, e, g = var
    roots = [L * x for x in v]
    def mon(rs):
        p = [mp.mpf(1)]
        for r in rs: p = pmul(p, [-r, mp.mpf(1)])
        return p[:-1]
    coeffs = mon(roots[:g]) + mon(roots[g:])
    res, E1, M, R1, c = build(coeffs, k, w0, *var)
    # relative scaling
    W = [w0, mp.mpf(-1)]
    WR1 = pmul(W, R1)
    out = [res[0] / (abs(WR1[k]) + 1), res[1]]
    M2 = pmul(M, M)
    for j in range(k):
        out.append(res[2 + j] / (abs(M2[j]) + abs(res[2 + j]) + mp.mpf(10) ** -30 + abs(M2[j]) * 0))
    return out


def lm(fun, v, iters=200, tol=mp.mpf(10) ** -40):
    v = [mp.mpf(x) for x in v]; lamb = mp.mpf('1e-3')
    f = fun(v); n2 = sum(abs(x) ** 2 for x in f)
    for it in range(iters):
        h = [mp.mpf(10) ** (-mp.mp.dps // 2) * (1 + abs(x)) for x in v]
        J = mp.matrix(len(f), len(v))
        for k_ in range(len(v)):
            vp = list(v); vp[k_] += h[k_]; fp = fun(vp)
            for i in range(len(f)): J[i, k_] = (fp[i] - f[i]) / h[k_]
        Fm = mp.matrix(f); JT = J.T; A = JT * J; g_ = JT * Fm
        while True:
            Ad = A + lamb * mp.diag([A[i, i] + 1e-30 for i in range(len(v))])
            try: dv = mp.lu_solve(Ad, -g_)
            except ZeroDivisionError: lamb *= 10; continue
            vn = [v[i] + dv[i] for i in range(len(v))]
            fn = fun(vn); nn = sum(abs(x) ** 2 for x in fn)
            if nn < n2:
                v, f, n2 = vn, fn, nn; lamb = max(lamb / 10, mp.mpf('1e-20')); break
            lamb *= 10
            if lamb > 1e20: return v, n2
        if n2 < tol: break
    return v, n2


def search(d, tries=200, var=None, seed=1, dps=40, verbose=True):
    mp.mp.dps = dps
    k = (d - 3) // 8; w0 = w0_of(d); L = abs(w0)
    if var is None:
        e = k % 3; var = (1, e, (k - e) // 3)
    eps, e, g = var
    import random
    rnd = random.Random(seed)
    found = []
    for it in range(tries):
        # random monic G and R2 with roots spread over W in (w0, 0) (u in (-1, 0)), as observed
        sgn = 1 if w0 > 0 else -1
        v0 = [mp.mpf(sgn * rnd.uniform(0.02, 0.98)) for _ in range(k)]     # roots W / |w0| in (w0, 0)/|w0|
        v, n2 = lm(lambda x: scaled_residual(x, k, w0, var), v0)
        if n2 < mp.mpf(10) ** -30:
            if not any(max(abs(a - b) / (1 + abs(b)) for a, b in zip(v, f)) < 1e-12 for f in found):
                found.append(v)
                if verbose: print(f'  try {it}: converged |F|^2 = {mp.nstr(n2, 3)}', flush=True)
    return k, w0, var, found


# ---------------- fast double-precision version (numpy + scipy LM), fixed natural scalings ----------------
def np_residual(v, k, w0, var):
    """v: the k roots of R1 in W divided by |w0|.  Residuals scaled by their natural sizes
    (M_j ~ |w0|^(k-j), so (Q - M^2)_j ~ |w0|^(2k-j))."""
    import numpy as np
    Pn = np.polynomial.polynomial
    eps, e, g = var
    L = abs(w0)
    roots = np.asarray(v) * L
    def inW(cs):                                    # sum c_i W^i  with W = w0 - t, as t-poly
        out = np.zeros(1); Wp = np.array([1.0])
        for c in cs:
            out = Pn.polyadd(out, c * Wp); Wp = Pn.polymul(Wp, [w0, -1.0])
        return out
    G = inW(Pn.polyfromroots(roots[:g])) if g else np.array([1.0])
    R2 = inW(Pn.polyfromroots(roots[g:]))
    R1 = Pn.polymul(G, R2)
    WR1 = Pn.polymul([w0, -1.0], R1)
    B = Pn.polymul([0.0, 1.0] if eps else [1.0], inW(np.array(FE[e], dtype=float)))
    D0 = Pn.polymul(B, Pn.polypow(G, 3))
    D0 = np.concatenate([D0, np.zeros(max(0, k + 2 - len(D0)))])
    WR1 = np.concatenate([WR1, np.zeros(max(0, k + 2 - len(WR1)))])
    c = WR1[k + 1] / D0[k + 1]
    D = c * D0
    diff = D[:k + 2] - WR1[:k + 2]
    E1 = diff[:k] / 6.0
    Phi = Pn.polysub(Pn.polysub(Pn.polymul(WR1, Pn.polypow(E1, 2)), 2 * Pn.polypow(E1, 3)), Pn.polypow(R1, 3))
    tPhi = Pn.polymul([0.0, 1.0], Phi)
    Q, rem = Pn.polydiv(tPhi, np.trim_zeros(D, 'b'))
    Q = np.concatenate([Q, np.zeros(max(0, 2 * k + 1 - len(Q)))])
    M = np.zeros(k + 1); M[k] = 1.0
    for i in range(k - 1, -1, -1):
        acc = sum(M[j] * M[k + i - j] for j in range(i + 1, k))
        M[i] = (Q[k + i] - acc) / 2.0
    M2 = Pn.polymul(M, M)
    out = [diff[k] / L ** 1, Q[2 * k] - 1.0]
    out += [(Q[j] - M2[j]) / L ** (2 * k - j) for j in range(k)]
    return np.array(out, dtype=float)


def np_search(d, tries=500, var=None, seed=1, verbose=True):
    import numpy as np
    from scipy.optimize import least_squares
    k = (d - 3) // 8; w0 = float(w0_of(d))
    if var is None:
        e = k % 3; var = (1, e, (k - e) // 3)
    rng = np.random.default_rng(seed)
    found = []
    for it in range(tries):
        v0 = -rng.uniform(0.02, 0.98, size=k) if w0 < 0 else rng.uniform(0.02, 0.98, size=k)
        try:
            sol = least_squares(np_residual, v0, args=(k, w0, var), method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
        except Exception:
            continue
        if np.linalg.norm(sol.fun) < 1e-9:
            key = np.sort(sol.x[var[2]:])
            if not any(np.allclose(np.concatenate([f[:var[2]], np.sort(f[var[2]:])]), np.concatenate([sol.x[:var[2]], key]), atol=1e-8) for f in found):
                found.append(sol.x)
                if verbose: print(f'  try {it}: converged |F| = {np.linalg.norm(sol.fun):.2e}, roots/|w0| = {np.round(sol.x, 10)}', flush=True)
    return k, w0, var, found


if __name__ == '__main__':
    d = int(sys.argv[1]); tries = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    var = tuple(int(x) for x in sys.argv[3:6]) if len(sys.argv) > 5 else None
    t0 = time.time()
    k, w0f, var, found_np = np_search(d, tries, var)
    # refine each double-precision hit in mpmath
    mp.mp.dps = 50
    w0 = w0_of(d)
    found = []
    for x in found_np:
        v, n2 = lm(lambda y: scaled_residual(y, k, w0, var), [mp.mpf(float(t_)) for t_ in x])
        found.append(v)
    print(f'd={d} k={k} w0={mp.nstr(w0, 10)} variant (eps,e,g)={var}: {len(found)} solutions  [{time.time() - t0:.0f}s]')
    sys.path.insert(0, here)
    import hesse_sweep as H
    Xd = json.load(open(os.path.join(here, '..', 'data', 'level1_deltaX.json')))
    Rh = mp.mpf(Xd[str(d)]['X']); y0 = H.TAU[d][1]; lam = mp.sqrt(4 * mp.mpc(w0))
    for vr in found:
        L = abs(w0); eps_, e_, g_ = var
        def mon(rs):
            p = [mp.mpf(1)]
            for r in rs: p = pmul(p, [-r, mp.mpf(1)])
            return p[:-1]
        rts = [L * x for x in vr]
        v = mon(rts[:g_]) + mon(rts[g_:])
        print('  R1 roots in W:', [mp.nstr(r, 20) for r in rts])
        res, E1, M, R1, c = build(v, k, w0, *var)
        E = [mp.mpf(0)] + E1                               # E = t E1
        R = pscale([mp.mpf(0)] + R1, -1)                   # R = -t R1  (t-polynomial)
        # P(s) = E(s^2) + s M(s^2);  R(s) = R(t = s^2)
        Ps = [mp.mpf(0)] * (2 * k + 2)
        for i, x in enumerate(E): Ps[2 * i] += x
        for i, x in enumerate(M): Ps[2 * i + 1] += x
        Rs = [mp.mpf(0)] * (2 * len(R) - 1)
        for i, x in enumerate(R): Rs[2 * i] += x
        Dv = H.Dbeta([mp.mpc(x) for x in Ps], [mp.mpc(x) for x in Rs], lam)
        print('  D(beta)/(Im tau0 R(h1)) =', mp.nstr(Dv / (y0 * Rh), 25) if Dv is not None else None)
        print('  c =', mp.nstr(c, 20), ' R1 (in t) =', [mp.nstr(x, 20) for x in R1])
        print('  E1 =', [mp.nstr(x, 20) for x in E1]); print('  M =', [mp.nstr(x, 20) for x in M])


