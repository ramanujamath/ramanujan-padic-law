"""Guided search for the Hesse sections at d = 8k + 3 (d = 11, 19, 27, 43, 67, 163), notes Subsection 14.6.

Theory used to cut the search down (all observed at d = 11, 19, 27 and explained by Shioda's formula):
  * shape (deg P, deg_w R) = (2k+1, k+1) with the shared factor:  P = s P1(s), R = (W - w0) R1(W),
    P1 monic of degree 2k with real coefficients, R1 monic of degree k  (3k real unknowns);
  * the roots of P1, scaled by sqrt|w0|, lie near the unit circle at arguments in (0, pi/2) (k conjugate
    pairs), and the roots of R1, written as u = s^2/|w0| = (w0 - W)/|w0|, are spread over (-1, 0).
Instead of a total-degree homotopy (3^(3k) paths) we start a damped least-squares solve
(Levenberg-Marquardt on the full overdetermined system, in variables scaled by powers of |w0|) from
structured guesses with random jitter, and keep converged points.  A hit is confirmed by the ratio
D(beta)/(Im tau0 R(h1)(tau0)) = +-40 (hesse_sweep.Dbeta).

Usage:  python3 hesse_guided.py d [tries] [seed]
"""
import json, os, sys, time
import numpy as np
from scipy.optimize import least_squares

here = os.path.dirname(os.path.abspath(__file__))
P = np.polynomial.polynomial
J = {11: -32768, 19: -884736, 27: -12288000, 43: -884736000, 67: -147197952000, 163: -262537412640768000}


def w0_of(d):
    j = J[d]
    return -abs(j / 64) ** (1 / 3) if j < 0 else (j / 64) ** (1 / 3)


def unpack(v, k, L):
    """v: 3k scaled reals -> E (deg k, e0 = 0), M (deg k, monic), R1 (deg k, monic), as t / W polynomials."""
    e = np.concatenate([[0.0], v[:k] * L ** (k + 1.5 - np.arange(1, k + 1))])           # e_i ~ L^(k+1.5-i)
    o = np.concatenate([v[k:2 * k] * L ** (k - np.arange(0, k)), [1.0]])               # o_i ~ L^(k-i)
    r = np.concatenate([v[2 * k:] * L ** (k - np.arange(0, k)), [1.0]])                # R1 coeffs ~ L^(k-i)
    return e, o, r


def residual(v, k, w0):
    L = abs(w0)
    e, o, r1 = unpack(v, k, L)
    W = np.array([w0, -1.0])
    R1 = np.zeros(1)
    Wp = np.array([1.0])
    for c in r1:
        R1 = P.polyadd(R1, c * Wp); Wp = P.polymul(Wp, W)
    R = P.polymul(np.array([0.0, -1.0]), R1)                     # (W - w0) = -t
    tM2 = P.polymul([0, 1], P.polypow(o, 2))
    F = P.polysub(P.polyadd(2 * P.polypow(e, 3), 6 * P.polymul(e, tM2)),
                  P.polysub(P.polypow(R, 3), P.polymul(P.polymul(W, R), P.polysub(P.polypow(e, 2), tM2))))
    # fixed length (numpy trims trailing zeros); scale equation j (coefficient of t^j) by L^(3k+4.5-j)
    F = np.concatenate([F, np.zeros(max(0, 3 * k + 5 - len(F)))])[:3 * k + 5]
    j = np.arange(len(F))
    return F / L ** (3 * k + 4.5 - j)


def guess(k, w0, rng, jitter):
    """Structured initial point from the root pattern."""
    L = abs(w0)
    th = (np.arange(k) + 0.5) / k * (np.pi / 2) * (1 + jitter * rng.normal(size=k))
    rad = (1.0 + 0.15 * rng.random()) * (1 + jitter * rng.normal(size=k))
    sigma = np.concatenate([rad * np.exp(1j * th), rad * np.exp(-1j * th)])
    if rng.random() < 0.5:
        sigma = -sigma                                            # s -> -s orientation
    P1 = np.real(P.polyfromroots(np.sqrt(L) * sigma))            # monic, low -> high, degree 2k
    u = -(np.arange(k) + 0.5) / k * (1 + jitter * rng.normal(size=k))
    Wr = w0 - u * L
    R1 = np.real(P.polyfromroots(Wr))
    # P = s P1 = E(s^2) + s M(s^2): E(t) = sum_{j odd} p1_j t^((j+1)/2), M(t) = sum_{j even} p1_j t^(j/2)
    e = np.array([P1[j] for j in range(1, 2 * k, 2)])            # e_1..e_k
    o = np.array([P1[j] for j in range(0, 2 * k, 2)])            # o_0..o_{k-1}
    v = np.concatenate([e / L ** (k + 1.5 - np.arange(1, k + 1)), o / L ** (k - np.arange(0, k)),
                        R1[:k] / L ** (k - np.arange(0, k))])
    return v


def search(d, tries=300, seed=1, verbose=True, check=True, stop=True):
    k = (d - 3) // 8
    w0 = w0_of(d)
    rng = np.random.default_rng(seed)
    found = []
    t0 = time.time()
    for it in range(tries):
        v0 = guess(k, w0, rng, jitter=0.25 * rng.random())
        sol = least_squares(residual, v0, args=(k, w0), method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        if np.linalg.norm(sol.fun) < 1e-10 and not any(np.allclose(sol.x, f, rtol=1e-6) for f in found):
            found.append(sol.x)
            r = ratio(d, k, w0, sol.x) if check else None
            if verbose:
                print(f'  try {it}: converged, |F| = {np.linalg.norm(sol.fun):.2e}, D(beta)/(y0 R) = {r}  ({time.time() - t0:.1f}s)', flush=True)
                if r is not None:
                    print('  coefficients:', ' '.join(f'{c:.15g}' for c in to_full(sol.x, k, w0)), flush=True)
            if stop and r is not None and abs(abs(r) - 40) < 1e-6:
                return k, w0, [sol.x]
    return k, w0, found


def ratio(d, k, w0, v):
    import mpmath as mp
    sys.path.insert(0, here)
    import hesse_sweep as H
    mp.mp.dps = 30
    Xd = json.load(open(os.path.join(here, '..', 'data', 'level1_deltaX.json')))
    Rh = mp.mpf(Xd[str(d)]['X']); y0 = H.TAU[d][1]; lam = mp.sqrt(4 * mp.mpc(w0))
    Pp, Rp = H.to_poly(to_full(v, k, w0), 2 * k + 1, k + 1, mp.mpf(w0))
    Dv = H.Dbeta(Pp, Rp, lam)
    return None if Dv is None else float(mp.re(Dv / (y0 * Rh)))


def to_full(v, k, w0):
    """Full coefficient vector in the hesse_sweep convention for shape (2k+1, k+1): e_0..e_k, o_0..o_k, r_0..r_k."""
    L = abs(w0)
    e, o, r1 = unpack(v, k, L)
    R = P.polymul(np.array([-w0, 1.0]), r1)                      # (W - w0) R1 in W
    return list(e) + list(o) + list(R[:k + 1])


if __name__ == '__main__':
    d = int(sys.argv[1]); tries = int(sys.argv[2]) if len(sys.argv) > 2 else 300; seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    k, w0, found = search(d, tries, seed)
    print(f'd={d} k={k} w0={w0:.6g}: {len(found)} distinct converged points')
    if found:
        import mpmath as mp
        sys.path.insert(0, here)
        import hesse_sweep as H
        mp.mp.dps = 30
        Xd = json.load(open(os.path.join(here, '..', 'data', 'level1_deltaX.json')))
        Rh = mp.mpf(Xd[str(d)]['X']); y0 = H.TAU[d][1]; lam = mp.sqrt(4 * mp.mpc(w0))
        for v in found:
            full = to_full(v, k, w0)
            Pp, Rp = H.to_poly(full, 2 * k + 1, k + 1, mp.mpf(w0))
            Dv = H.Dbeta(Pp, Rp, lam)
            print('  ratio D(beta)/(y0 R) =', None if Dv is None else mp.nstr(Dv / (y0 * Rh), 15))
            print('  coefficients:', ' '.join(f'{c:.12g}' for c in full))
