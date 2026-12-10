"""Exact search for Hesse sections with msolve (F4 + FGLM, Berthomieu--Eder--Safey El Din), notes Subsection 14.6.

Same system as hesse_singular.py, with two reductions that matter for the Groebner basis:
  * shared-factor mode 's' (P(0) = 0, R = (W - w0) R1), as at d = 11, 19;
  * for n odd, when the top equation reads c (o_top^2 - 1) = 0 (true for the shapes (2k+1, k+1, s)), the
    symmetry s -> -s (P <-> P~) lets us fix o_top = +1.  This removes the +- pair: a section is a single point.
msolve is run first over F_p (-g 2: reduced Groebner basis; dimension and degree are read off), then, if the
ideal is zero-dimensional and nonempty, over Q with a rational parametrization (-P 1).

Usage:  python3 hesse_msolve.py d n m [s] [p|0] [threads]
        python3 hesse_msolve.py d plan NMAX [timeout]      Shioda-pruned shapes: F_p screen, then exact
        MSOLVE=/path/to/msolve  (from the PyPI package passagemath-msolve: .../sage_wheels/bin/msolve)
"""
import os, subprocess, sys, time
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hesse_singular import system, w0_exact


def fix_leading(eqs, vars_, n):
    """n odd: set the top coefficient of M (o_{(n-1)/2}) to 1."""
    if n % 2 == 1:
        top = sp.Symbol(f'o{(n - 1) // 2}')
        # only valid if some equation is c (o_top^2 - 1): then s -> -s identifies o_top = -1 with +1
        ok = any(q.free_symbols == {top} and sp.expand(q / sp.Poly(q, top).LC()) == top ** 2 - 1 for q in eqs)
        if top in vars_ and ok:
            eqs = [sp.expand(q.subs(top, 1)) for q in eqs]
            eqs = [q for q in eqs if q != 0]
            vars_ = [v for v in vars_ if v != top]
    return eqs, vars_


def msolve_file(eqs, vars_, p, path):
    rows = []
    for q in eqs:
        q = sp.expand(q * sp.denom(sp.together(q)))
        rows.append(str(q).replace('**', '^').replace(' ', ''))
    with open(path, 'w') as f:
        f.write(','.join(str(v) for v in vars_) + '\n' + str(p) + '\n' + ',\n'.join(rows) + '\n')


def run(d, n, m, sfac, p=65521, threads=2, timeout=3600, exe=None, fix=True):
    exe = exe or os.environ['MSOLVE']
    w0, mpoly = w0_exact(d)
    if mpoly is not None:
        raise ValueError('msolve driver: rational w0 only (use hesse_singular.py for d = 12, 27)')
    eqs, vars_ = system(n, m, w0, sfac)
    if fix:
        eqs, vars_ = fix_leading(eqs, vars_, n)
    tag = f'd={d} shape ({n},{m}){" s" if sfac else ""}'
    print(f'{tag}: {len(vars_)} unknowns, {len(eqs)} equations, char {p}', flush=True)
    inp = f'/tmp/ms_{d}_{n}_{m}{"s" if sfac else ""}_{p}.in'; out = inp[:-3] + '.out'
    msolve_file(eqs, vars_, p, inp)
    args = [exe, '-f', inp, '-o', out, '-t', str(threads)]
    args += ['-g', '2'] if p else ['-P', '1']
    t0 = time.time()
    try:
        r = subprocess.run(args, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        print(f'  timeout {timeout}s'); return None
    txt = open(out).read() if os.path.exists(out) else ''
    print(f'  msolve {time.time() - t0:.1f}s, rc={r.returncode}', flush=True)
    return txt, r.stdout + r.stderr


def empty_basis(txt):
    """True if the reduced Groebner basis printed by msolve -g 2 is the unit ideal (no solutions)."""
    body = ''.join(txt.split('#---')[-1].split())
    return body.rstrip(':') in ('[1]', '[1*1]', '[1^1]')


def plan_sweep(d, NMAX, p=65521, timeout=600, threads=2, sing_timeout=30):
    """Hybrid screen over the Shioda-pruned shapes: Singular over F_p first (fast, and robust on empty or
    positive-dimensional ideals, where msolve 0.8.0 can stall); msolve only where Singular times out; a
    nonempty zero-dimensional ideal is then solved over Q by msolve (rational parametrization)."""
    from hesse_sweep import plan
    from hesse_singular import run_shape
    for N, n, m, sf in plan(d, NMAX):
        tag = f'd={d} shape ({n},{m}){" s" if sf else ""} N={N}'
        r = run_shape(d, n, m, sf, p, sing_timeout)
        if r is not None:
            dim, vdim, _ = r
            print(f'{tag}: Singular F_p dim={dim} vdim={vdim}', flush=True)
            if dim == -1:
                continue
            if dim > 0:
                print('   positive-dimensional over F_p: skipped (degenerate component)', flush=True)
                continue
        else:
            print(f'{tag}: Singular timeout ({sing_timeout}s) -> msolve', flush=True)
            rr = run(d, n, m, sf, p, threads, timeout)
            if rr is None or empty_basis(rr[0]):
                print('   ' + ('msolve timeout' if rr is None else 'empty over F_p'), flush=True)
                continue
        print('   NONEMPTY over F_p; solving over Q with msolve', flush=True)
        r2 = run(d, n, m, sf, 0, threads, 4 * timeout)
        if r2:
            print(r2[0][:3000], flush=True)
        return n, m, sf


if __name__ == '__main__':
    if sys.argv[2] == 'plan':
        plan_sweep(int(sys.argv[1]), int(sys.argv[3]), timeout=int(sys.argv[4]) if len(sys.argv) > 4 else 600)
        sys.exit(0)
    d, n, m = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    sfac = len(sys.argv) > 4 and sys.argv[4] == 's'
    p = int(sys.argv[5]) if len(sys.argv) > 5 else 65521
    th = int(sys.argv[6]) if len(sys.argv) > 6 else 2
    res = run(d, n, m, sfac, p, th)
    if res:
        txt, log = res
        print(txt[:4000]); print(log[-1500:])
