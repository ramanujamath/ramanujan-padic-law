"""Exact search for Hesse sections with Singular (notes, Subsection 14.6).

Writes the system  2E^3 + 6tEM^2 + W R (E^2 - tM^2) - R^3 = 0  (all t-coefficients) for a shape (n, m) at an
integral w0 as a Singular script, optionally in shared-factor mode (P(0) = 0, R = (W - w0) R1), and runs
Singular: Groebner basis (modStd / std over F_p), dimension, and the factorized components (facstd), from which
sections with rational coefficients are read off directly.

Usage:  python3 hesse_singular.py d n m [s] [p]      (p: work over F_p instead of Q)
        python3 hesse_singular.py d plan NMAX [timeout]   Shioda-pruned shapes, F_p screen then exact solve
If w0 is irrational (d = 12, 27), the ring is Q(a) with a^3 = k cube-free, w0 = rational * a.
The Singular binary is taken from $SINGULAR or PATH.
"""
import os, subprocess, sys, shutil
import sympy as sp

J = {7: -3375, 8: 8000, 11: -32768, 12: 54000, 16: 287496, 19: -884736, 27: -12288000, 28: 16581375,
     43: -884736000, 67: -147197952000, 163: -262537412640768000}


A = sp.Symbol('a')


def w0_exact(d):
    """w0 = cube root of j/64, as (value, minpoly of the parameter a or None)."""
    c = sp.Rational(J[d], 64)
    r = sp.integer_nthroot(abs(c.p), 3), sp.integer_nthroot(c.q, 3)
    if r[0][1] and r[1][1]:
        return sp.sign(c) * sp.Rational(r[0][0], r[1][0]), None
    # write |c| = u^3 * k with k cube-free integer: w0 = sign * u * a, a^3 = k
    num, den = abs(c.p) * c.q ** 2, c.q ** 3                    # |c| = num / den, den a cube
    u, k = 1, num
    for q, e in sp.factorint(num).items():
        u *= q ** (e // 3); k //= q ** (3 * (e // 3))
    return sp.sign(c) * sp.Rational(u, sp.integer_nthroot(den, 3)[0]) * A, A ** 3 - k


def system(n, m, w0, sfac):
    t = sp.symbols('t')
    ne, no = n // 2 + 1, (n + 1) // 2
    e = list(sp.symbols(f'e0:{ne}')); o = list(sp.symbols(f'o0:{no}'))
    if sfac: e[0] = sp.Integer(0)
    W = w0 - t
    if sfac:
        r = list(sp.symbols(f'r0:{m - 1}')) if m > 1 else []
        R = (W - w0) * (W ** (m - 1) + sum(c * W ** k for k, c in enumerate(r)))
    else:
        r = list(sp.symbols(f'r0:{m}')) if m > 0 else []
        R = W ** m + sum(c * W ** k for k, c in enumerate(r))
    E = sum(c * t ** i for i, c in enumerate(e)); M = sum(c * t ** i for i, c in enumerate(o))
    F = sp.expand(2 * E ** 3 + 6 * t * E * M ** 2 + W * R * (E ** 2 - t * M ** 2) - R ** 3)
    eqs = [c for c in sp.Poly(F, t).all_coeffs() if c != 0]
    vars_ = [v for v in e + o + r if isinstance(v, sp.Symbol)]
    return eqs, vars_


def singular_script(eqs, vars_, p=0, minpoly=None):
    vs = ','.join(str(v) for v in vars_)
    if minpoly is None:
        lines = [f'ring R = {p},({vs}),dp;', 'option(redSB);']
    else:
        lines = [f'ring R = ({p},a),({vs}),dp;', f'minpoly = {str(minpoly).replace("**", "^")};', 'option(redSB);']
    lines.append('ideal I = ' + ',\n  '.join(str(sp.expand(q * sp.denom(sp.together(q)))).replace('**', '^') for q in eqs) + ';')
    if p == 0 and minpoly is None:
        lines += ['LIB "modstd.lib";', 'ideal G = modStd(I);']
    else:
        lines += ['ideal G = std(I);']
    lines += ['print("dim"); print(dim(G)); print("vdim"); print(vdim(G));',
              'if (dim(G) == 0 and vdim(G) <= 12) { print("BASIS"); print(G); }',
              'list L = facstd(G);', 'print("components"); print(size(L));',
              'int i; for (i = 1; i <= size(L); i++) { if (vdim(std(L[i])) == 1) { print("POINT"); print(L[i]); } }',
              'quit;']
    return '\n'.join(lines)


def run_shape(d, n, m, sfac, p=0, timeout=600, exe=None):
    """Run one shape; returns (dim, vdim, stdout) or None on timeout."""
    w0, mpoly = w0_exact(d)
    eqs, vars_ = system(n, m, w0, sfac)
    path = f'/tmp/hesse_{d}_{n}_{m}{"s" if sfac else ""}_{p}.sing'
    open(path, 'w').write(singular_script(eqs, vars_, p, mpoly))
    exe = exe or os.environ.get('SINGULAR') or shutil.which('Singular')
    try:
        out = subprocess.run([exe, '-q', path], capture_output=True, text=True, timeout=timeout).stdout
    except subprocess.TimeoutExpired:
        return None
    toks = out.split()
    dim = int(toks[toks.index('dim') + 1]) if 'dim' in toks else None
    vdim = int(toks[toks.index('vdim') + 1]) if 'vdim' in toks else None
    return dim, vdim, out


def plan_sweep(d, NMAX, p=32003, timeout=300):
    """Shapes allowed by the Shioda window (hesse_sweep.plan), over F_p first; zero-dimensional ideals with
    points are re-solved over Q (or Q(a))."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from hesse_sweep import plan
    for N, n, m, sf in plan(d, NMAX):
        import time
        t0 = time.time()
        r = run_shape(d, n, m, sf, p, timeout)
        tag = f'd={d} shape ({n},{m}){" s" if sf else ""} N={N}'
        if r is None:
            print(f'{tag}: timeout ({timeout}s) over F_{p}', flush=True); continue
        dim, vdim, out = r
        print(f'{tag}: over F_{p} dim={dim} vdim={vdim} [{time.time() - t0:.0f}s]', flush=True)
        if dim == 0 and vdim and vdim > 0:
            r2 = run_shape(d, n, m, sf, 0, 4 * timeout)
            print(r2[2] if r2 else '  (exact solve timed out)', flush=True)
            return n, m, sf


if __name__ == '__main__':
    if sys.argv[2] == 'plan':
        plan_sweep(int(sys.argv[1]), int(sys.argv[3]), timeout=int(sys.argv[4]) if len(sys.argv) > 4 else 300)
        sys.exit(0)
    d, n, m = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    sfac = len(sys.argv) > 4 and sys.argv[4] == 's'
    p = int(sys.argv[5]) if len(sys.argv) > 5 else 0
    w0, mpoly = w0_exact(d)
    eqs, vars_ = system(n, m, w0, sfac)
    print(f'd={d} w0={w0}{" (" + str(mpoly) + " = 0)" if mpoly is not None else ""} shape ({n},{m}){" s" if sfac else ""}:'
          f' {len(vars_)} unknowns, {len(eqs)} equations', flush=True)
    script = singular_script(eqs, vars_, p, mpoly)
    path = f'/tmp/hesse_{d}_{n}_{m}{"s" if sfac else ""}.sing'
    open(path, 'w').write(script)
    exe = os.environ.get('SINGULAR') or shutil.which('Singular')
    out = subprocess.run([exe, '-q', path], capture_output=True, text=True)
    print(out.stdout[-6000:], out.stderr[-2000:])

