"""Driver for hesse_homotopy.c: sweep (deg P, deg_w R) at the level-1 CM points and test every
nondegenerate section found against the archimedean prediction (notes, Subsection 14.6).

For each accepted solution [P : P~ : R] the script computes D(beta) at the real embedding with
lambda = +-sqrt(4 w0) (Proposition prop:hessebeta) and prints D(beta)/(Im(tau0) R(h1)(tau0)).
For the known cases d = 7, 8, 12 this ratio is +-40.

Usage:  python3 hesse_sweep.py d n m [procs]        (builds the C solver if needed)
        python3 hesse_sweep.py d all NMAX           (all (n, m) with n + 1 + m <= NMAX)
"""
import json, os, subprocess, sys, math
import mpmath as mp

here = os.path.dirname(os.path.abspath(__file__))
J = {7: -3375, 8: 8000, 11: -32768, 12: 54000, 16: 287496, 19: -884736, 27: -12288000, 28: 16581375,
     43: -884736000, 67: -147197952000, 163: -262537412640768000}
TAU = {7: (mp.mpf(1) / 2, mp.sqrt(7) / 2), 8: (0, mp.sqrt(2)), 11: (mp.mpf(1) / 2, mp.sqrt(11) / 2), 12: (0, mp.sqrt(3)),
       16: (0, 2), 19: (mp.mpf(1) / 2, mp.sqrt(19) / 2), 27: (mp.mpf(1) / 2, mp.sqrt(27) / 2), 28: (0, mp.sqrt(7)),
       43: (mp.mpf(1) / 2, mp.sqrt(43) / 2), 67: (mp.mpf(1) / 2, mp.sqrt(67) / 2), 163: (mp.mpf(1) / 2, mp.sqrt(163) / 2)}
EXE = '/tmp/hesse_homotopy'


def build():
    src = os.path.join(here, 'hesse_homotopy.c')
    if not os.path.exists(EXE) or os.path.getmtime(EXE) < os.path.getmtime(src):
        subprocess.run(['gcc', '-O2', '-march=native', '-o', EXE, src, '-lm'], check=True)


def w0_of(d):
    j = J[d]
    r = mp.cbrt(abs(mp.mpf(j)) / 64)
    return r if j > 0 else -r


def run(n, m, w0, procs=2, seed=1):
    N = n // 2 + 1 + (n + 1) // 2 + m
    total = 3 ** N
    cuts = [total * k // procs for k in range(procs + 1)]
    ps = [subprocess.Popen([EXE, str(n), str(m), mp.nstr(w0, 17), str(cuts[k]), str(cuts[k + 1]), str(seed)],
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True) for k in range(procs)]
    sols, info = [], []
    for p in ps:
        out, err = p.communicate()
        info.append(err.strip().splitlines()[-1] if err.strip() else '')
        for line in out.splitlines():
            f = line.split()
            if f[0] != 'SOL':
                continue
            vals = [complex(float(f[4 + 2 * i]), float(f[5 + 2 * i])) for i in range((len(f) - 4) // 2)]
            sols.append((float(f[1]), float(f[2]), float(f[3]), vals))
    return sols, info, total


def dedupe(sols, tol=1e-7):
    out = []
    for s in sols:
        v = s[3]
        if not any(max(abs(a - b) for a, b in zip(v, u[3])) < tol * (1 + max(abs(a) for a in v)) for u in out):
            out.append(s)
    return out


def BW(x):
    x = mp.mpc(x)
    if abs(x) < mp.mpf(10) ** (-mp.mp.dps + 5) or abs(x - 1) < mp.mpf(10) ** (-mp.mp.dps + 5):
        return mp.mpf(0)                              # D(0) = D(1) = 0 (common roots of P, P~, R)
    return mp.im(mp.polylog(2, x)) + mp.arg(1 - x) * mp.log(abs(x))


def to_poly(vals, n, m, w0):
    NE, NO = n // 2 + 1, (n + 1) // 2
    e, o, r = vals[:NE], vals[NE:NE + NO], vals[NE + NO:]
    P = [mp.mpc(0)] * (n + 1)
    for i, c in enumerate(e): P[2 * i] = mp.mpc(c)
    for i, c in enumerate(o): P[2 * i + 1] = mp.mpc(c)
    # R(W) = W^m + sum r_k W^k, W = w0 - s^2  -> coefficients in s
    R = [mp.mpc(0)] * (2 * m + 1)
    for k in range(m + 1):
        ck = mp.mpc(1) if k == m else mp.mpc(r[k])
        for i in range(k + 1):                       # (w0 - s^2)^k = sum binom(k,i) w0^(k-i) (-s^2)^i
            R[2 * i] += ck * mp.binomial(k, i) * w0 ** (k - i) * (-1) ** i
    return P, R


def Dbeta(P, R, lam):
    Pf = lambda s: sum(c * s ** i for i, c in enumerate(P))
    Rf = lambda s: sum(c * s ** i for i, c in enumerate(R))
    def rz(cs):
        while len(cs) > 1 and abs(cs[-1]) < mp.mpf(10) ** -30: cs = cs[:-1]
        if len(cs) == 1: return []
        if len(cs) == 2: return [-cs[0] / cs[1] + lam / 2]
        return [x + lam / 2 for x in mp.polyroots(list(reversed(cs)), maxsteps=400, extraprec=400)]
    p = rz(P); q = [lam - x for x in p]; rho = rz(R)
    R0 = Rf(-lam / 2)
    if abs(R0) < 1e-20 or abs(Pf(-lam / 2)) < 1e-20:
        return None
    pp = (Pf(-lam / 2) / R0) ** 3
    try:
        return BW(pp) / 3 + 3 * (sum(BW((a - b) / a) for a in p for b in q) - sum(BW((a - r) / a) for a in p for r in rho)
                                 + sum(BW((b - r) / b) for b in q for r in rho))
    except (ZeroDivisionError, ValueError):
        return None


def analyse(d, n, m, sols):
    X = json.load(open(os.path.join(here, '..', 'data', 'level1_deltaX.json')))
    Rh = mp.mpf(X[str(d)]['X']); y0 = TAU[d][1]
    w0 = w0_of(d)
    lam = mp.sqrt(4 * mp.mpc(w0))
    rows = []
    for res, R0abs, E0abs, vals in sols:
        P, R = to_poly(vals, n, m, w0)
        Dv = Dbeta(P, R, lam)
        rows.append(('ok', None if Dv is None else Dv / (y0 * Rh)))
    return rows


if __name__ == '__main__':
    mp.mp.dps = 30
    build()
    d = int(sys.argv[1])
    if sys.argv[2] == 'all':
        NMAX = int(sys.argv[3])
        jobs = [(n, m) for m in range(0, NMAX) for n in range(1, NMAX) if n // 2 + 1 + (n + 1) // 2 + m <= NMAX]
    else:
        jobs = [(int(sys.argv[2]), int(sys.argv[3]))]
    procs = int(sys.argv[4]) if len(sys.argv) > 4 and sys.argv[2] != 'all' else 2
    w0 = w0_of(d)
    for n, m in jobs:
        sols, info, total = run(n, m, w0, procs)
        sols = dedupe(sols)
        rows = analyse(d, n, m, sols)
        good = [r for r in rows if r[0] == 'ok']
        ratios = sorted({mp.nstr(r[1], 12) for r in good if r[1] is not None})
        print(f'd={d} (n,m)=({n},{m}) paths={total}: {len(sols)} distinct solutions, {len(good)} nondegenerate;'
              f' D(beta)/(y0 R) = {ratios}', flush=True)
