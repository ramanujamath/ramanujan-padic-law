"""Numerical multistart solve of the structured norm-form system (hesse_norm.system_structured).

The unknowns are the rational coefficients beta_j of B and g_i of G. Rescale them as
b_j = rho^(nB-j) x_j and g_i = |w0|^(g-i) y_i, normalise each equation by its largest
coefficient, and run Levenberg-Marquardt from many random starts.

Usage: KSIGN=.. MSIGN=.. python3 hesse_norm_numeric.py d [starts] [seed]
"""
import os, sys, time
import numpy as np
import sympy as sp
from scipy.optimize import least_squares

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hesse_norm as hn


def build(d):
    eqs, vars_, (k, w0, var) = hn.system_structured(d)
    g = var[2]; nB = k - g
    rho = 0.6 * float(abs(w0)) ** 0.5
    xs = sp.symbols(f'x0:{len(vars_)}')
    sub = {}
    for j in range(nB):
        sub[vars_[j]] = xs[j] * sp.Float(rho) ** (nB - j)
    for i in range(g):
        sub[vars_[nB + i]] = xs[nB + i] * sp.Float(abs(w0)) ** (g - i)
    for i in range(nB + g, len(vars_)):
        sub[vars_[i]] = xs[i]
    neqs = []
    for e in eqs:
        e2 = sp.expand(e.subs(sub))
        P = sp.Poly(e2, *xs)
        mx = max(abs(float(c)) for c in P.coeffs())
        neqs.append(sp.expand(e2 / mx))
    f = sp.lambdify([xs], neqs, 'numpy')
    J = sp.lambdify([xs], sp.Matrix(neqs).jacobian(xs).tolist(), 'numpy')
    scale = [rho ** (nB - j) for j in range(nB)] + [float(abs(w0)) ** (g - i) for i in range(g)] + [1.0] * (len(vars_) - nB - g)
    return f, J, len(xs), scale, vars_, (k, w0, var)


def main():
    d = int(sys.argv[1]); starts = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    t0 = time.time()
    f, J, n, scale, vars_, info = build(d)
    print(f'd={d} info={info} n={n} build {time.time()-t0:.1f}s', flush=True)
    rng = np.random.default_rng(seed)
    F = lambda x: np.array(f(x), dtype=float)
    Jf = lambda x: np.array(J(x), dtype=float)
    best = None
    for it in range(starts):
        x0 = rng.normal(size=n) * rng.choice([0.3, 1, 3])
        try:
            r = least_squares(F, x0, jac=Jf, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
        except Exception:
            continue
        c = float(np.linalg.norm(r.fun))
        if best is None or c < best[0]:
            best = (c, r.x)
        if c < 1e-9:
            vals = r.x * np.array(scale)
            print(f'HIT start {it} |F|={c:.2e}', flush=True)
            for v, val in zip(vars_, vals):
                print(f'  {v} = {val:.10f}', flush=True)
            return
        if it % 200 == 0:
            print(f'  start {it}: best |F| {best[0]:.3e}  ({time.time()-t0:.0f}s)', flush=True)
    print('no hit; best', best[0])


if __name__ == '__main__':
    main()


def refine(d, x_unscaled, dps=80):
    """Newton refinement of a hit to dps digits (in unscaled variables); returns mpf list."""
    import mpmath as mp
    mp.mp.dps = dps
    eqs, vars_, info = hn.system_structured(d)
    f = sp.lambdify([vars_], eqs, 'mpmath')
    Jm = sp.lambdify([vars_], sp.Matrix(eqs).jacobian(vars_).tolist(), 'mpmath')
    x = mp.matrix([mp.mpf(v) for v in x_unscaled])
    for _ in range(60):
        F = mp.matrix(f(list(x))); Jx = mp.matrix(Jm(list(x)))
        dx = mp.lu_solve(Jx.T * Jx, Jx.T * F)
        x -= dx
        if mp.norm(dx) < mp.mpf(10) ** (-dps + 10):
            break
    return vars_, list(x), mp.norm(mp.matrix(f(list(x))))
