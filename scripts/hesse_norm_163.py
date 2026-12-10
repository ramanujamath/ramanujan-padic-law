"""Norm-form search at d = 163 (pure cube: e = 2, deg G = 6, deg B = 14; 22 unknowns).

The spurious near-solutions have residual ~ e^{-pi sqrt d} (about 4e-18 at d = 163), below float64
resolution, so every float candidate (|F| < tol) is refined with mpmath at 80 digits and kept only if
the residual goes below 1e-50.  Usage: python3 hesse_norm_163.py msign starts seed [d g1 g2 g3]
"""
import os, sys, time, json
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.optimize import least_squares

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hesse_norm_mixed as hm


def main():
    msign = int(sys.argv[1]); starts = int(sys.argv[2]); seed = int(sys.argv[3])
    d = int(sys.argv[4]) if len(sys.argv) > 4 else 163
    gs = tuple(int(a) for a in sys.argv[5:8]) if len(sys.argv) > 7 else (0, 0, ((d - 3) // 8 - 2) // 3)
    t0 = time.time()
    eqs, vars_, degs, pieces = hm.system_mixed(d, 2, *gs, msign)
    w0 = pieces['w0']
    rho = 0.6 * float(abs(w0)) ** 0.5
    xs = sp.symbols(f'x0:{len(vars_)}')
    scale = [sp.Float(rho, 50) ** dg for dg in degs]
    neqs = []
    for eq in eqs:
        e2 = sp.expand(eq.subs({v: xs[i] * scale[i] for i, v in enumerate(vars_)}))
        mx = max(abs(cf) for cf in sp.Poly(e2, *xs).coeffs())
        neqs.append(sp.expand(e2 / mx))
    print(f'd={d} gs={gs} msign={msign}: {len(vars_)} unknowns, {len(neqs)} equations, build {time.time()-t0:.0f}s', flush=True)
    f = sp.lambdify([xs], neqs, 'numpy'); J = sp.lambdify([xs], sp.Matrix(neqs).jacobian(xs).tolist(), 'numpy')
    fm = sp.lambdify([xs], neqs, 'mpmath'); Jm = sp.lambdify([xs], sp.Matrix(neqs).jacobian(xs).tolist(), 'mpmath')
    F = lambda x: np.array(f(x), dtype=float); Jf = lambda x: np.array(J(x), dtype=float)
    rng = np.random.default_rng(seed); best = np.inf; ncand = 0
    for it in range(starts):
        x0 = rng.normal(size=len(xs)) * rng.choice([0.3, 1, 3])
        try:
            res = least_squares(F, x0, jac=Jf, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=600)
        except Exception:
            continue
        c = float(np.linalg.norm(res.fun)); best = min(best, c)
        if it % 100 == 0:
            print(f'  start {it}: best {best:.2e}, candidates {ncand} ({time.time()-t0:.0f}s)', flush=True)
        if c > 1e-12:
            continue
        ncand += 1
        mp.mp.dps = 80
        y = mp.matrix([mp.mpf(v) for v in res.x]); lam = mp.mpf('1e-8')
        n1 = mp.norm(mp.matrix(fm(list(y))))
        for _ in range(80):
            Fv = mp.matrix(fm(list(y))); Jx = mp.matrix(Jm(list(y))); A = Jx.T * Jx; g = Jx.T * Fv; n0 = mp.norm(Fv)
            while lam < 1e30:
                y2 = y - mp.lu_solve(A + lam * mp.diag([A[i, i] for i in range(A.rows)]), g)
                n1 = mp.norm(mp.matrix(fm(list(y2))))
                if n1 < n0: y = y2; lam = max(lam / 10, mp.mpf('1e-40')); break
                lam *= 10
            if n1 < mp.mpf(10) ** -60 or lam >= 1e30: break
        print(f'  candidate at start {it}: float |F| {c:.1e}, refined |F| {mp.nstr(n1, 3)}', flush=True)
        if n1 < mp.mpf(10) ** -50:
            vals = {str(v): mp.nstr(y[i] * mp.mpf(scale[i]), 60) for i, v in enumerate(vars_)}
            print('HIT', json.dumps(vals), flush=True)
            json.dump(vals, open(f'/root/hit_d{d}_m{msign}_s{seed}.json', 'w'))
            return
    print('done, no hit; best float', best)


if __name__ == '__main__':
    main()
