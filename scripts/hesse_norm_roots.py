"""Pure-cube norm form, parametrised by roots (observed at d = 19, 43, 67):

  * B(s) = prod_j (s - i sigma_j y_j) with 0 < y_1 < ... < y_n < sqrt|w0| and alternating signs
    sigma_1 = -msign, sigma_{j+1} = -sigma_j;
  * G(W) = prod_i (W - w0 - |w0| u_i), 0 < u_i < 1 (real roots t = -|w0| u_i);
  * c = -1, kappa = -2 i msign.
Bounded least squares (trf) over (y, u) from random sorted starts, then mpmath refinement of the
rational unknowns at 80 digits; a hit must reach |F| < 1e-50.

Usage: FIXCK=1 python3 hesse_norm_roots.py d msign starts seed
"""
import os, sys, time, json
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.optimize import least_squares

os.environ['FIXCK'] = '1'
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hesse_norm_mixed as hm


def main():
    d, msign, starts, seed = (int(a) for a in sys.argv[1:5])
    k = (d - 3) // 8; g = (k - 2) // 3; n = k - g
    t0 = time.time()
    eqs, vars_, degs, pieces = hm.system_mixed(d, 2, 0, 0, g, msign)
    w0 = int(pieces['w0']); Y = abs(w0) ** 0.5
    xs = sp.symbols(f'x0:{len(vars_)}')
    rho = 0.6 * Y
    scale = [sp.Float(rho, 50) ** dg for dg in degs]
    neqs = []
    for eq in eqs:
        e2 = sp.expand(eq.subs({v: xs[i] * scale[i] for i, v in enumerate(vars_)}))
        mx = max(abs(cf) for cf in sp.Poly(e2, *xs).coeffs())
        neqs.append(sp.expand(e2 / mx))
    f = sp.lambdify([xs], neqs, 'numpy')
    fm = sp.lambdify([xs], neqs, 'mpmath'); Jm = sp.lambdify([xs], sp.Matrix(neqs).jacobian(xs).tolist(), 'mpmath')
    scl = np.array([float(sc) for sc in scale])
    sig = np.array([(-msign) * (-1) ** j for j in range(n)])
    sq3 = 3 ** 0.5
    print(f'd={d} n={n} g={g} msign={msign}: {len(vars_)} unknowns, {len(neqs)} eqs, build {time.time()-t0:.0f}s', flush=True)

    def params_to_x(p):
        y = p[:n]; u = p[n:]
        roots = 1j * sig * y
        cB = np.poly(roots)[::-1]                    # low -> high, monic
        # b_j = coeff_j / sqrt(-3)^((n-j) mod 2): real when the structure holds
        b = np.array([(cB[j] / ((1j * sq3) ** ((n - j) % 2))).real for j in range(n)])
        cG = np.poly(w0 + abs(w0) * u)[::-1].real
        x = np.concatenate([b, cG[:g]])
        return x / scl

    def F(p):
        return np.array(f(params_to_x(p)), dtype=float)

    rng = np.random.default_rng(seed); best = np.inf
    lo = np.concatenate([np.full(n, 1e-6), np.full(g, 1e-6)]); hi = np.concatenate([np.full(n, Y * (1 - 1e-9)), np.full(g, 1 - 1e-9)])
    for it in range(starts):
        p0 = np.concatenate([np.sort(rng.uniform(0, Y, n)) ** 1, rng.uniform(0, 1, g)])
        p0 = np.concatenate([np.sort(Y * rng.beta(2, 0.7, n)), rng.uniform(0, 1, g)]) if it % 2 else p0
        try:
            if os.environ.get('METHOD', 'lm') == 'lm':
                r = least_squares(F, p0, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=200 * (n + g))
            else:
                r = least_squares(F, p0, bounds=(lo, hi), method='trf', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000, x_scale='jac')
        except Exception as ex:
            continue
        c = float(np.linalg.norm(r.fun)); best = min(best, c)
        if it % int(os.environ.get('EVERY', '20')) == 0:
            print(f'  start {it}: best {best:.2e} ({time.time()-t0:.0f}s)', flush=True)
        if c > 1e-11:
            continue
        mp.mp.dps = 80
        y = mp.matrix([mp.mpf(v) for v in params_to_x(r.x)]); lam = mp.mpf('1e-8'); n1 = mp.norm(mp.matrix(fm(list(y))))
        for _ in range(60):
            Fv = mp.matrix(fm(list(y))); Jx = mp.matrix(Jm(list(y))); A = Jx.T * Jx; gv = Jx.T * Fv; n0 = mp.norm(Fv)
            while lam < 1e30:
                y2 = y - mp.lu_solve(A + lam * mp.diag([A[i, i] for i in range(A.rows)]), gv)
                n1 = mp.norm(mp.matrix(fm(list(y2))))
                if n1 < n0: y = y2; lam = max(lam / 10, mp.mpf('1e-40')); break
                lam *= 10
            if n1 < mp.mpf(10) ** -60 or lam >= 1e30: break
        print(f'  candidate at start {it}: |F| {c:.1e} -> {mp.nstr(n1, 3)}  y/sqrt|w0| = {np.round(r.x[:n] / Y, 4).tolist()} u = {np.round(r.x[n:], 4).tolist()}', flush=True)
        if n1 < mp.mpf(10) ** -50:
            vals = {str(v): mp.nstr(y[i] * mp.mpf(scale[i]), 60) for i, v in enumerate(vars_)}
            print('HIT', json.dumps(vals), flush=True)
            json.dump(vals, open(f'/root/hit_roots_d{d}_s{seed}.json', 'w'))
            return
    print('done, no hit; best', best)


if __name__ == '__main__':
    main()
