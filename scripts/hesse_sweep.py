"""Driver for hesse_homotopy.c: sweep (deg P, deg_w R) at the level-1 CM points and test every
nondegenerate section found against the archimedean prediction (notes, Subsection 14.6).

For each accepted solution [P : P~ : R] the script computes D(beta) at the real embedding with
lambda = +-sqrt(4 w0) (Proposition prop:hessebeta) and prints D(beta)/(Im(tau0) R(h1)(tau0)).
For the known cases d = 7, 8, 12 this ratio is +-40.

Usage:  python3 hesse_sweep.py d n m [s]           one shape (s: shared-factor mode)
        python3 hesse_sweep.py d all NMAX           all shapes with at most NMAX unknowns
        python3 hesse_sweep.py d plan NMAX          only shapes allowed by Shioda's formula (below), stop at first hit

Pruning (plan mode).  The six sections found so far all have height h(S) = 2 Im(tau0)^2 = d/2.  For a shape
(n, m) with P, R coprime, x_W = -P P~ / R^2 has S.O = 2m at the roots of R and max(0, n - 2m - 2) at z = oo,
so h = 4 + 2 S.O - contr with contr = i(18 - i)/18 from the I_18 fibre.  In shared-factor mode (s | P, s^2 | R)
S.O = 2m - 1 + max(0, n - 2m - 2).  A shape is run only if its h_max - d/2 is one of the possible contr values.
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


CONTR = sorted({i * (18 - i) / 18 for i in range(18)})


def unknowns(n, m, sfac):
    return n // 2 + 1 + (n + 1) // 2 + m - (2 if sfac and m > 0 else (1 if sfac else 0))


def hmax(n, m, sfac):
    SO = (2 * m - 1 if sfac and m > 0 else 2 * m) + max(0, n - 2 * m - 2)
    return 4 + 2 * SO


def plan(d, NMAX):
    h0 = d / 2
    jobs = []
    for sf in (False, True):
        for m in range(0, NMAX):
            for n in range(1, 2 * NMAX + 2):
                if sf and m == 0: continue
                N = unknowns(n, m, sf)
                if N > NMAX or N < 1: continue
                diff = hmax(n, m, sf) - h0
                if any(abs(diff - c) < 1e-9 for c in CONTR):
                    jobs.append((N, n, m, sf))
    return sorted(jobs)


def run(n, m, w0, procs=2, seed=1, sfac=False):
    N = unknowns(n, m, sfac)
    total = 3 ** N
    cuts = [total * k // procs for k in range(procs + 1)]
    ps = [subprocess.Popen([EXE, str(n), str(m), mp.nstr(w0, 17), str(cuts[k]), str(cuts[k + 1]), str(seed),
                            's' if sfac else '-'],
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
    stop = False
    if sys.argv[2] == 'all':
        NMAX = int(sys.argv[3])
        jobs = sorted((unknowns(n, m, False), n, m, False) for m in range(0, NMAX) for n in range(1, 2 * NMAX)
                      if unknowns(n, m, False) <= NMAX)
    elif sys.argv[2] == 'plan':
        jobs = plan(d, int(sys.argv[3])); stop = True
        print(f'd={d}: h0 = {d / 2}; {len(jobs)} shapes to run:', [(n, m, 's' if sf else '') for _, n, m, sf in jobs], flush=True)
    else:
        sf = len(sys.argv) > 4 and sys.argv[4] == 's'
        jobs = [(unknowns(int(sys.argv[2]), int(sys.argv[3]), sf), int(sys.argv[2]), int(sys.argv[3]), sf)]
    w0 = w0_of(d)
    import time
    for N, n, m, sf in jobs:
        t0 = time.time()
        sols, info, total = run(n, m, w0, 2, sfac=sf)
        sols = dedupe(sols)
        rows = analyse(d, n, m, sols)
        ratios = sorted({mp.nstr(r[1], 12) for r in rows if r[1] is not None})
        hit = any(abs(abs(r[1]) - 40) < 1e-6 for r in rows if r[1] is not None)
        print(f'd={d} shape ({n},{m}){" s" if sf else ""} N={N} paths={total}: {len(sols)} solutions;'
              f' D(beta)/(y0 R) = {ratios}  [{time.time() - t0:.0f}s]{"  HIT" if hit else ""}', flush=True)
        if hit and stop:
            for (res, R0, cond, vals), r in zip(sols, rows):
                if r[1] is not None and abs(abs(r[1]) - 40) < 1e-6:
                    print('  section:', ' '.join(f'{v.real:.15g}{v.imag:+.3g}j' for v in vals), flush=True)
            break
