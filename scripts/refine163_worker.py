"""High-precision refiner for candidates dumped by norm163.c (DUMP=file).

At d = 163 the Jacobian is so ill-conditioned that even __float128 may stall a genuine solution near
1e-14, so the C solver's own quad test is not decisive.  This worker reads each dumped candidate
(scaled vector, see norm_resid.h), converts it to the rational unknowns (beta_j, g_i), and runs
Levenberg-Marquardt at 80 digits on the normalised structured system (hesse_norm_mixed, pure cube,
c = -1, kappa = -2 i msign).  Genuine: |F| < 1e-50; near-solutions stall near 1e-17..1e-20.

Usage: FIXCK=1 python3 refine163_worker.py dumpfile [d msign]   (polls the file; Ctrl-C to stop)
"""
import os, sys, time, json
if not os.environ.get('GS'): os.environ['FIXCK'] = '1'   # pure cube with c, kappa fixed; GS=g1,g2,g3 (and E) = general splitting, c and kappa free
import sympy as sp
import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hesse_norm_mixed as hm


def build(d, msign):
    k = int(os.environ.get('KOVER', (d - 3) // 8))
    if os.environ.get('GS'):
        g1, g2, g3 = (int(a) for a in os.environ['GS'].split(',')); e = int(os.environ.get('E', '2'))
    else:
        g1, g2, g3, e = 0, 0, (k - 2) // 3, 2
    l = k - g1 - g2 - g3
    eqs, vars_, degs, pieces = hm.system_mixed(d, e, g1, g2, g3, msign)
    w0 = int(pieces['w0'])
    rho = sp.sqrt(sp.Integer(-w0))
    sc = []                                   # unscaled = sc * x (x = C's scaled variable)
    for dd in (g1, g2, l):
        for j in range(dd):
            ex = dd - j; sc.append(rho ** ex / (sp.sqrt(3) if ex % 2 else 1))
    for i in range(g3):
        sc.append(rho ** (2 * (g3 - i)))
    sc += [sp.Integer(1)] * (len(vars_) - len(sc))      # c, kk
    n, g = l, g3
    xs = sp.symbols(f'x0:{len(vars_)}')
    neqs = []
    for eq in eqs:
        e2 = sp.expand(eq.subs({v: xs[i] * sp.N(sc[i], 60) for i, v in enumerate(vars_)}))
        mx = max(abs(c) for c in sp.Poly(e2, *xs).coeffs())
        neqs.append(sp.expand(e2 / mx))
    f = sp.lambdify([xs], neqs, 'mpmath')
    J = sp.lambdify([xs], sp.Matrix(neqs).jacobian(xs).tolist(), 'mpmath')
    return f, J, vars_, [sp.N(c, 60) for c in sc], n, g


def refine(f, J, x0, dps=int(os.environ.get('DPS', '50')), iters=60):
    mp.mp.dps = dps
    x = mp.matrix([mp.mpf(v) for v in x0]); lam = mp.mpf('1e-20')
    n1 = mp.norm(mp.matrix(f(list(x))))
    hist = [n1]
    for _ in range(iters):
        F = mp.matrix(f(list(x))); Jx = mp.matrix(J(list(x))); A = Jx.T * Jx; gv = Jx.T * F; n0 = mp.norm(F)
        ok = False
        while lam < 1e40:
            x2 = x - mp.lu_solve(A + lam * mp.diag([A[i, i] for i in range(A.rows)]), gv)
            n1 = mp.norm(mp.matrix(f(list(x2))))
            if n1 < n0: x = x2; lam = max(lam / 10, mp.mpf('1e-60')); ok = True; break
            lam *= 10
        hist.append(n1)
        if not ok or n1 < mp.mpf(10) ** -60: break
        if len(hist) > 12 and hist[-1] > hist[-8] * mp.mpf('0.5'): break      # stalled
    return x, n1


def structured(x, n, g, tol=2e-2):
    """Genuine sections (d = 19, 43, 67): every root of B is i*y with |y| < 1 (scaled), and every root
    of G (in W/rho^2) is real in (-1, 0).  Near-solutions violate this."""
    mp.mp.dps = 30
    co = [mp.mpc(1)] + [mp.mpc(x[j]) * (1j if (n - j) % 2 else 1) for j in reversed(range(n))]
    try:
        rB = mp.polyroots(co, maxsteps=300, extraprec=100)
        rG = mp.polyroots([mp.mpf(1)] + [x[n + i] for i in reversed(range(g))], maxsteps=300, extraprec=100) if g else []
    except Exception:
        return True
    okB = all(abs(r.real) < tol and abs(r.imag) < 1 + tol for r in rB)
    okG = all(abs(mp.im(r)) < tol and -1 - tol < mp.re(r) < tol for r in rG)
    return okB and okG


def main():
    path = sys.argv[1]; d = int(sys.argv[2]) if len(sys.argv) > 2 else 163; msign = int(sys.argv[3]) if len(sys.argv) > 3 else -1
    t0 = time.time()
    f, J, vars_, sc, n, g = build(d, msign)
    print(f'built d={d} in {time.time()-t0:.0f}s', flush=True)
    done = int(os.environ.get('SKIP', '0'))
    while True:
        lines = open(path).read().splitlines() if os.path.exists(path) else []
        for line in lines[done:]:
            parts = line.split(); st, fq = parts[0], parts[1]
            x0 = [mp.mpf(v) for v in parts[2:]]
            if os.environ.get('STRUCT') and not structured(x0, n, g):
                print(f'skip {st} (roots not genuine-shaped)', flush=True); continue
            t1 = time.time()
            x, res = refine(f, J, x0)
            print(f'cand start {st} quad {fq} -> 80-digit {mp.nstr(res, 3)} ({time.time()-t1:.0f}s)', flush=True)
            if res < mp.mpf(10) ** -int(os.environ.get('GENEXP', '35')):
                vals = {str(v): mp.nstr(x[i] * sc[i], 50) for i, v in enumerate(vars_)}
                print('GENUINE', json.dumps(vals), flush=True)
                json.dump(vals, open(f'/root/genuine_d{d}.json', 'w'))
        done = len(lines)
        if os.environ.get('ONESHOT'): return
        time.sleep(20)


if __name__ == '__main__':
    main()
