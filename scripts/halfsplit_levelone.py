"""Half-split survey for the level-one series, Rows 26-36 of Table tab:series of the main paper (s = 6, Chudnovsky = Row 36).

Same survey as scripts/halfsplit_survey.py (Rows 1-25), whose functions are reused unchanged:
S_p = sum_{k<p} (A k + B) a_k z^k,  a_k = (1/2)_k (1/6)_k (5/6)_k / k!^3 = (6k)!/((3k)! k!^3 1728^k),
S_p == B chi(p) p + c p^3 L(3-p, chi) (mod p^4) (Theorem thm:main; p = 13 excluded for Row 35, p = 17 for Row 36).
Split at h = (p-1)/2: S_p = S_lo + S_hi, S_hi = S_mid + S_top (terms of valuation 2, resp. 3; lem:halftop with s = 6).

Checks of lem:halftop for s = 6 at every prime of the range (exact, mod p^4 resp. p^3):
  (a) valuation pattern: v_k = 0 (k <= J), 1 (J < k <= h), 2 (h < k < p-J), 3 (p-J <= k < p), J = floor(p/6);
      no break at p/3 or 2p/3;
  (b) a_{p-j} == -mu_6 p^3/(j^3 a_j) (mod p^4), 1 <= j <= J, mu_6 = 5/72;
  (d) a_{p-j} == (-1)^J (p^2/(2s)) C(j-1, J) (j-1)!^2 / ((1/2)_j (x')_j) (mod p^3), J < j <= h,
      x' the one of 1/s, 1-1/s with x' + (p-1-J) == 0 (mod p).
Fits as in halfsplit_survey.py (same basis type, S = primes of 6 z (1-z) D_chi), on admissible primes 19 <= p < PMAX.
L(3-p, chi_D) mod p: table data/lvals/odd_D.txt where present, else an FFT evaluation of the generalized Bernoulli number
(cross-checked against the tables for D = -15, -120, -132, -163 at startup).
Usage: [JOBS=4] [BASIS=z] [SBOUND=64] [OUTTAG=_x] python3 scripts/halfsplit_levelone.py [PMAX] [rows...]
output (all rows, or any rows with OUTTAG): data/anomalous/outside/halfsplit_levelone{_Sz}{OUTTAG}.{txt,json}
Runs behind the paper: (1) 1200; (2) BASIS=z 1200; (3) BASIS=z OUTTAG=_row36 3500 36; (4) 1200 quad (see quad_part)."""
import sys, os, json
from fractions import Fraction as Fr
import numpy as np
from sympy import kronecker_symbol as kr, primerange
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import halfsplit_survey as hs
ROOT = hs.ROOT
F = Fr
# Row: (s, slope A, constant B, z, D of chi, c)   -- Table tab:series, Rows 26-36 (manuscript/main.tex)
LEVEL1 = {
 26: (6, 63, 8, F(-64, 125), -15, F(20)),            27: (6, 28, 3, F(27, 125), -20, F(-15, 2)),
 28: (6, 154, 15, F(-27, 512), -8, F(15)),           29: (6, 11, 1, F(4, 125), -15, F(-5, 8)),
 30: (6, 63, 5, F(8, 1331), -132, F(-5, 4)),         31: (6, 342, 25, F(-1, 512), -24, F(5, 2)),
 32: (6, 506, 31, F(-9, 64000), -120, F(5, 12)),     33: (6, 133, 8, F(64, 614125), -255, F(-5, 81)),
 34: (6, 5418, 263, F(-1, 512000), -15, F(5, 64)),   35: (6, 261702, 10177, F(-1, 85184000), -1320, F(5, 104)),
 36: (6, 545140134, 13591409, F(-1728, 640320 ** 3), -40020, F(5, 36992)),
}
hs.ROWS.update(LEVEL1)

_chi = {}
def Lfft(D, p):
    """L(3-p, chi_D) mod p.  B_{n,chi} == (1/(fp)) sum_{0<=a<fp} chi(a) a^n (mod p), n = p-2, f = |D|.  With a = r + p u
    (0<=r<p, 0<=u<f): (r+pu)^n == r^n + n p u r^(n-1) (mod p^2) and sum_u chi(r+pu) = 0, so
    sum/p == n sum_r r^(n-1) T(r mod f), T(rho) = sum_u u chi(rho+pu) = sum_w chi(w) ((w-rho) p^(-1) mod f)  (cyclic, FFT)."""
    f = abs(D); n = p - 2
    if D not in _chi: _chi[D] = np.array([kr(D, a) for a in range(f)], dtype=np.float64)
    pp = pow(p, -1, f)
    sm = ((-pp * np.arange(f, dtype=np.int64)) % f).astype(np.float64)
    T = np.rint(np.fft.irfft(np.fft.rfft(_chi[D]) * np.fft.rfft(sm), f)).astype(np.int64)
    tot = 0
    for r in range(1, p): tot = (tot + pow(r, n - 1, p) * int(T[r % f])) % p
    return (-tot * pow(f, -1, p)) % p          # L = -B/n, B = n tot / f

# BASIS=z: build every basis on S' = primes of 6 z instead of S = primes of 6 z (1-z) D_chi.  Every law found on S
# (here and in Rows 1-25) involves only primes of 6 z; S' keeps the number of features small enough for ~190 primes,
# which matters for Rows 33, 35, 36 (on S the pruning step meets spurious relations and the fit is underdetermined).
_orig_setup = hs.setup
def setup(row, PMAX):
    PS, S = _orig_setup(row, PMAX)
    if os.environ.get('BASIS') == 'z':
        z = hs.ROWS[row][3]; S = sorted({2, 3} | hs.pf(z.numerator) | hs.pf(z.denominator))
    return PS, S
hs.setup = setup

_orig_Lval = hs.Lval
def Lval(D, p):
    t = hs.Ltab(D)
    if p in t: return t[p]
    t[p] = Lfft(D, p); return t[p]
hs.Lval = Lval

def selftest():
    ok = n = 0
    for D in (-15, -120, -132, -163):
        t = hs.Ltab(D)
        for p in [q for q in sorted(t) if 19 <= q < 400]:
            n += 1; ok += (Lfft(D, p) == t[p])
    return ok, n

def check_lemma(row, p):
    """lem:halftop (a), (b), (d) for s = 6 at p.  Returns (ok_a, n_top, ok_b, n_mid, ok_d)."""
    s = 6; P = p ** 4; P3 = p ** 3; al = (F(1, 2), F(1, 6), F(5, 6)); J = p // 6; h = (p - 1) // 2
    a = [1]; v = [0]
    for k in range(p - 1):
        t = a[-1]; vv = v[-1]
        for x in al:
            num = x.numerator + k * x.denominator
            vv += (num % p == 0); t = t * num * pow(x.denominator, -1, P) % P
        a.append(t * pow((k + 1) ** 3, -1, P) % P); v.append(vv)
    want = [0 if k <= J else 1 if k <= h else 2 if k < p - J else 3 for k in range(p)]
    ok_a = (v == want)
    mu = hs.md(F(5, 72), P)
    ok_b = all((a[p - j] + mu * p ** 3 * pow(j ** 3 * a[j], -1, P)) % P == 0 for j in range(1, J + 1))
    xb = next(x for x in (F(1, 6), F(5, 6)) if (x.numerator + (p - 1 - J) * x.denominator) % p == 0)
    ok_d = True; fac = 1; ph = 1; pb = 1; binom = 1   # (j-1)!, (1/2)_j, (x')_j mod p, C(j-1, J)
    from math import comb
    for j in range(1, h + 1):
        if j > 1: fac = fac * (j - 1) % p
        ph = ph * hs.md(F(1, 2) + j - 1, p) % p; pb = pb * hs.md(xb + j - 1, p) % p
        if j <= J: continue
        u = (-1) ** J * comb(j - 1, J) * fac * fac * pow(2 * s * ph * pb, -1, p) % p
        ok_d &= (a[p - j] - u * p * p) % P3 == 0
    return ok_a, J, ok_b, h - J, ok_d

def _one(r, PMAX):
    buf = []
    PS, S = hs.setup(r, PMAX)
    lc = [check_lemma(r, p) for p in PS]
    res = hs.survey(r, PMAX, out=buf.append)
    # replace the s-generic top check line by the s = 6 lemma checks
    buf = [t for t in buf if 'lem:halftop (a_(p-j)' not in t]
    buf.insert(1, f'  lem:halftop, s=6: (a) {sum(x[0] for x in lc)}/{len(PS)}; (b) {sum(x[2] for x in lc)}/{len(PS)} '
                  f'({sum(x[1] for x in lc)} terms); (d) {sum(x[4] for x in lc)}/{len(PS)} ({sum(x[3] for x in lc)} terms)')
    res['lemma'] = [sum(x[0] for x in lc), sum(x[2] for x in lc), sum(x[4] for x in lc), len(PS)]
    res['S'] = S
    return buf, res

def quad_part(PMAX, out):
    """Second part (argument 'quad'), with the tools of scripts/halfsplit_quadlog.py (wave 3, task 3):
    A  lem:halfmid for s = 6: S_mid/p^2 == the closed truncated sum (P2closed), all eleven rows;
    C  p^3 digit of S_hi for the four rows with z > 0 (27, 29, 30, 33), basis of halfsplit_quadlog part C with the field
       of the row's p^2 constant (Q(i) for 27, 29, 33; Q(sqrt-2) for 30), L(3-p,chi) subtracted with its full coefficient c;
    L  whether L(3-p,chi) itself lies in that basis (if not, c_hi = c is forced)."""
    import halfsplit_quadlog as Q
    Q.Lval = Lval
    Q.LAMFIELD.update({27: (-1, None), 29: (-1, None), 30: (-2, None), 33: (-1, None)})
    out('A. lem:halfmid (s = 6): S_mid/p^2 == -(1/12) J!^3 N!/(h!(2J+1)!) z^(-J) sum_{n<=N} (B-A(J+1+n)) t_n z^(-n) (mod p)')
    for row in sorted(LEVEL1):
        PS, _ = hs.setup(row, PMAX)
        ok = sum((hs.pieces(row, p)['mid'] // p ** 2 - Q.P2closed(row, p)) % p == 0 for p in PS)
        out(f'  Row {row}: {ok}/{len(PS)}')
    out('C. p^3 digit of S_hi, z > 0 rows, with quadratic-field dilogarithms (halfsplit_quadlog.run_row_C)')
    from multiprocessing import Pool
    from functools import partial
    rows = [27, 29, 30, 33]
    with Pool(int(os.environ.get('JOBS', '4'))) as pool:
        for buf in pool.map(partial(Q.run_row_C, PMAX=PMAX), rows, chunksize=1):
            for t in buf: out(t)
    out('L. is L(3-p,chi) in the span of the same basis (10 quadratic dilogarithms, as in C)?  If not, c_hi = c is forced.')
    for row in rows:
        PS, S, ch, m, c2, ln, y3 = Q.p3data(row, PMAX)
        D = hs.ROWS[row][4]
        names, cols = Q.basis3(row, PS, S, ch, m, ln, 10)
        names, cols = hs.prune(names, cols, PS)
        yL = [Lval(D, p) for p in PS]
        r = hs.fit(PS, yL, names, cols, min(len(PS) - 30, 3 * len(names) + 30))
        out(f'  Row {row}: best {r[1] if r else 0}/{len(PS)} in {len(names)} features -> ' + ('IN SPAN' if r and r[1] == len(PS) else 'not in span'))

if __name__ == '__main__':
    args = sys.argv[1:]
    if args and args[-1] == 'quad':
        PMAX = int(args[0]) if len(args) > 1 else 1200
        fn = os.path.join(ROOT, 'data', 'anomalous', 'outside', 'halfsplit_levelone_quad.txt'); fh = open(fn, 'w')
        def out(t): print(t, flush=True); fh.write(t + '\n'); fh.flush()
        out(__doc__.split('\n')[0]); out(f'part quad, PMAX={PMAX}'); quad_part(PMAX, out); sys.exit()
    PMAX = int(args[0]) if args else 1200
    rows = [int(a) for a in args[1:]] or sorted(LEVEL1)
    tag = '_Sz' if os.environ.get('BASIS') == 'z' else ''
    tag += os.environ.get('OUTTAG', '')
    fn = os.path.join(ROOT, 'data', 'anomalous', 'outside', f'halfsplit_levelone{tag}.txt') \
        if (not args[1:] or os.environ.get('OUTTAG')) else None
    fh = open(fn, 'w') if fn else None
    def out(t):
        print(t, flush=True)
        if fh: fh.write(t + '\n'); fh.flush()
    out(__doc__.split('\n')[0]); out(f'PMAX={PMAX}, basis primes: ' + ("S' = primes of 6z" if os.environ.get('BASIS') == 'z' else 'S = primes of 6z(1-z)D'))
    ok, n = selftest(); out(f'FFT L-values vs tables (D=-15,-120,-132,-163; 19<=p<400): {ok}/{n}')
    from multiprocessing import Pool
    from functools import partial
    with Pool(int(os.environ.get('JOBS', '4'))) as pool:
        done = pool.map(partial(_one, PMAX=PMAX), rows, chunksize=1)
    allres = []
    for buf, res in done:
        for t in buf: out(t)
        allres.append(res)
    if fh: json.dump(allres, open(fn.replace('.txt', '.json'), 'w'), indent=1)
