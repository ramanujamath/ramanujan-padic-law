"""Wave 3, task 3: the positive-z rows of obs:halfsplit (Rows 6, 7, 8, 14, 15, 16, 18, 19, 20) and Row 12.

Parts (each prints its own block; output data/anomalous/outside/halfsplit_quadlog.txt):
 A  lem:halfmid check: for every row with s = 3, 4, the p^2 digit of S_hi equals the closed truncated sum
      S_mid/p^2 == -(1/(2s)) J!^3 N! / (h! (2J+1)!) z^(-J) sum_{n<=N} (B - A(J+1+n)) t_n z^(-n)   (mod p),
      t_n = (J+1)_n^3 / (n! (J+3/2)_n (2J+2)_n),  h = (p-1)/2, J = floor(p/s), N = h-J-1.
 B  the p^2 constant: lam_m(l) (sqrt(m)-coefficient of log_p(alpha^(p^2-1))/(p(p+1)), N(alpha) = +-l^e) as a Lucas
      quotient, and uniqueness of the field m among all imaginary/real quadratic lam's supported on S u {5,7,11,13}.
 C  p^3 search with quadratic-field dilogarithms: basis = chi * [1, q_l q_m, Li2(x) rational S-units, lam q_l, lam^2,
      lam lam', (a and b components of) Li2_p(xi) for xi in Q(sqrt m) with xi, 1-xi S-units (computed in
      F_p[t]/(t^2-m)), b-components times q_l] + L(3-p,chi) + chi_d(p) L(3-p, chi chi_d) (d > 0 on S)
      + chi_m-twisted L-values L(3-p, chi_m psi) for odd psi = chi_m chi_d.
 D  Row 12: the -17/8 : 1/4 split (tests listed in the block).
Usage: [JOBS=4] python3 scripts/halfsplit_quadlog.py [PMAX] [parts]   (default PMAX 1200, parts ABCD)"""
import sys, os, math, itertools
from fractions import Fraction as Fr
from math import factorial
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from halfsplit_survey import (ROWS, pieces, md, qq, fit, prune, Lval, Ltab, fdisc, fund_discs, setup, lam_gens, lam,
                              feat2, fmt, pf)
from fit_p3dilog import li2, sunits
from fit_p3log import qlog
from sympy import primerange, kronecker_symbol as kr
import sympy as sp
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
F = Fr
LAMROWS = {6: (-2, {'lam(3)': 1}), 7: (-2, None), 8: (-5, None), 14: (-2, None), 15: (-2, None),
           16: (7, None), 18: (-3, None), 19: (-11, None), 20: (-2, None)}
LAMFIELD = {**LAMROWS, 12: (-3, None)}   # Row 12: field of chi (rule of the s = 4 rows); lam_-3(3) = 0

def P2closed(row, p):
    s, A, B, z, D, c = ROWS[row]; h = (p - 1) // 2; J = p // s; N = h - J - 1
    pre = -pow(2 * s, -1, p) * factorial(J) ** 3 * factorial(N) * pow(factorial(h) * factorial(2 * J + 1), -1, p) \
        * pow(md(z, p), (-J) % (p - 1), p)
    w = md(1 / z, p); half = md(F(1, 2), p); t = 1; S = 0
    for n in range(N + 1):
        S += (B - A * (J + 1 + n)) * t * pow(w, n, p)
        if n < N: t = t * pow(J + 1 + n, 3, p) * pow((n + 1) * (J + 1 + half + n) * (2 * J + 2 + n) % p, -1, p) % p
    return pre * S % p

def partA(PMAX, out):
    out('A. lem:halfmid: S_mid/p^2 == closed truncated sum (mod p), all rows with s = 3, 4')
    for row in [r for r in ROWS if ROWS[r][0] > 2]:
        PS, _ = setup(row, PMAX)
        ok = sum((pieces(row, p)['mid'] // p ** 2 - P2closed(row, p)) % p == 0 for p in PS)
        out(f'  Row {row}: {ok}/{len(PS)}')

# ---------- arithmetic in F_p[t]/(t^2 - m) ----------
def qmul(x, y, m, M): return ((x[0] * y[0] + m * x[1] * y[1]) % M, (x[0] * y[1] + x[1] * y[0]) % M)
def qpow(x, e, m, M):
    r = (1, 0)
    while e:
        if e & 1: r = qmul(r, x, m, M)
        x = qmul(x, x, m, M); e >>= 1
    return r
def lucas_quot(u, v, w, m, p):
    """b-component of (alpha^(p^2-1) - 1)/p mod p, alpha = (u + v sqrt m)/w: the 'Fermat quotient' of alpha in Z_p[sqrt m]"""
    M = p * p; a = qpow((u % M, v % M), p * p - 1, m, M); wi = pow(pow(w, p * p - 1, M), -1, M)
    a = (a[0] * wi % M, a[1] * wi % M)
    return (a[0] - 1) // p % p, a[1] // p % p
_inv2 = {}
def li2q(xi, m, p):
    """(a, b): Li2_p(xi) = sum_{k<p} xi^k/k^2 = a + b sqrt m in F_p[t]/(t^2-m), xi = (u + v sqrt m)/w"""
    if p not in _inv2:
        inv = [0, 1] + [0] * (p - 2)
        for k in range(2, p): inv[k] = (p - (p // k) * inv[p % k] % p) % p
        _inv2[p] = [x * x % p for x in inv]
    iv = _inv2[p]; u, v, w = xi; wi = pow(w, -1, p); x = (u * wi % p, v * wi % p)
    t = (1, 0); a = b = 0
    for k in range(1, p):
        t = qmul(t, x, m, p); a += t[0] * iv[k]; b += t[1] * iv[k]
    return a % p, b % p

def smooth(n, S):
    n = abs(n)
    if n == 0: return False
    for l in S:
        while n % l == 0: n //= l
    return n == 1
def qsunits(m, S, U=40, V=12, W=None):
    """xi = (u + v sqrt m)/w, v != 0, with N(xi) and N(1-xi) S-units (S-smooth numerators and denominators),
    one representative per orbit of {xi, 1/xi, 1-xi, ...} and Galois conjugation"""
    W = W or sorted({d for d in range(1, 400) if smooth(d, S)})
    found = []
    def norm(u, v, w): return Fr(u * u - m * v * v, w * w)
    seen = set()
    for w in W:
        for v in range(1, V + 1):
            for u in range(-U, U + 1):
                if math.gcd(math.gcd(u, v), w) != 1: continue
                n1 = norm(u, v, w); n2 = norm(w - u, -v, w)
                if n1 == 0 or n2 == 0: continue
                if not (smooth(n1.numerator, S) and smooth(n1.denominator, S) and smooth(n2.numerator, S) and smooth(n2.denominator, S)):
                    continue
                key = (Fr(u, w), Fr(v, w))
                # orbit under x -> 1-x, 1/x, conj (compute 1/x = conj/N)
                def inv(k):
                    a, b = k; N_ = a * a - m * b * b; return (a / N_, -b / N_)
                orb = set()
                stack = [key]
                while stack:
                    k = stack.pop()
                    if k in orb: continue
                    orb.add(k)
                    for k2 in ((1 - k[0], -k[1]), inv(k) if (k[0] ** 2 - m * k[1] ** 2) else k, (k[0], -k[1])):
                        if k2 not in orb and len(orb) < 24: stack.append(k2)
                if orb & seen: continue
                seen |= orb
                found.append((u, v, w))
    return found

def p2fit(row, PS, ch, y2, m):
    """fit chi * (q_l, lam_m(l)) to the p^2 digit; returns coef dict and the lam generator table"""
    S = setup(row, 3000)[1]
    gs = lam_gens(m, S); ln = {f'lam[{m}]({g[0]})': g for g in gs}
    names = [f'q{l}' for l in S] + list(ln) + ([f'b{m}'] if m > 0 else [])
    from fit_p2 import beta
    cols = [[ch[i] * qq(l, p, 1) % p for i, p in enumerate(PS)] for l in S] + \
           [[ch[i] * lam(m, g, p) % p for i, p in enumerate(PS)] for g in gs] + \
           ([[ch[i] * beta(m, p) % p for i, p in enumerate(PS)]] if m > 0 else [])
    names, cols = prune(names, cols, PS)
    r = fit(PS, y2, names, cols, min(len(PS), 3 * len(names) + 30))
    assert r and r[1] == len(PS), (row, r)
    return r[0], ln

def m_ok(p): return all(p % q for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29))

def partB(PMAX, out):
    out('B. the p^2 constant')
    PS = [p for p in primerange(19, PMAX) if p not in (2, 3)]
    # lam_{-2}(3) = (1/2) * b-component of the Fermat quotient of alpha = 1 + sqrt(-2) ... normalisation check
    ok = 0
    for p in PS:
        a, b = lucas_quot(1, 1, 1, -2, p)
        ok += (lam(-2, (3, (1, 1, 1), 1), p) - b * pow(p + 1, -1, p)) % p == 0
    out(f'  lam_m(l) = b-component of (alpha^(p^2-1) - 1)/p (mod p) [since (p+1) == 1]: {ok}/{len(PS)} (m=-2, alpha=1+sqrt(-2))')
    # as a Lucas quotient: alpha^(p - eps) with eps = (m/p): U_{p-eps}(P,Q)/p, P = alpha + alpha', Q = N(alpha)
    ok = 0; tot = 0
    for p in PS:
        e = int(kr(-8, p)); M = p * p
        # U_n for roots alpha, alpha' : (alpha^n - alpha'^n)/(alpha - alpha')
        Pq, Qq = 2, 3
        U0, U1 = 0, 1
        for _ in range(p - e - 1): U0, U1 = U1, (Pq * U1 - Qq * U0) % M
        assert U1 % p == 0
        tot += 1
        # (alpha^(p-e))/Q^((p-e)/2) = 1 + p*X + ..., b-part of X = U_{p-e} * sqrt(m)/(p * Q^((p-e)/2)) up to the (p+1)/(p-e) scaling
        # X = alpha^(p-e) / 3^((1-e)/2) == 1 (mod p); b-part of X = U_(p-e)/3^((1-e)/2); lam == e * b-part of (X-1)/p
        val = (U1 // p) * pow(pow(Qq, (1 - e) // 2, p), -1, p) % p
        ok += (lam(-2, (3, (1, 1, 1), 1), p) - e * val) % p == 0
    out(f'  lam_(-2)(3) == e U_(p-e)(2,3) / (p 3^((1-e)/2)), e = (-8/p)  (mod p), U the Lucas sequence with roots 1+-sqrt(-2): {ok}/{tot}')
    # uniqueness of the field
    out('  field test: single-lam fits of the p^2 digit of S_hi with every quadratic field m (|m| <= 30 squarefree) and every')
    out('  l in S u {5,7,11,13} split or ramified, plus chi q_l (l in S u {5,7,11,13}); listed: all fits valid at every prime')
    MS = [m for m in range(-30, 31) if m not in (0, 1) and all(e == 1 for e in sp.factorint(abs(m)).values())]
    for row in LAMROWS:
        s, A, B, z, D, c = ROWS[row]; PSr, S = setup(row, min(PMAX, 500))
        S2 = sorted(set(S) | {5, 7, 11, 13}); PSr = [p for p in PSr if p not in S2 and m_ok(p)]; ch = [kr(D, p) for p in PSr]
        y = [P2closed(row, p) for p in PSr]
        base = [f'q{l}' for l in S2]; bcols = [[ch[i] * qq(l, p, 1) % p for i, p in enumerate(PSr)] for l in S2]
        hits = []
        for m in MS:
            for g in lam_gens(m, S2):
                col = [ch[i] * lam(m, g, p) % p for i, p in enumerate(PSr)]
                if all(v == 0 for v in col): continue
                nm = f'lam[{m}]({g[0]})'
                r = fit(PSr, y, base + [nm], bcols + [col], min(len(PSr), 3 * (len(base) + 1) + 30))
                if r and r[1] == len(PSr) and nm in r[0]: hits.append(f'{fmt(r[0])}')
        out(f'  Row {row} (z={z}): ' + ('; '.join(hits) if hits else 'no single-lam fit'))

def lamnat(m, g, p, k=2):
    """lam^nat = lam (1 + (1 - chi_m(p)) p)  (mod p^k): the sqrt(m)-coefficient of chi_m(p) p^-1 log_p(alpha^(p - chi_m(p)))"""
    e = int(kr(fdisc(m), p)); v = lam(m, g, p, k)
    return v * (1 + (1 - e) * p) % p ** k

def basis_rows(S):
    return sorted(S)

def p3data(row, PMAX):
    """primes, chi, basis primes S (those of 6 z D), the p^2 coefficient (fitted with the row's lam field) and
    y3 = p^3 digit of S_hi - chi p^2 [P2 with lam^nat] - c p^3 L(3-p, chi)"""
    s, A, B, z, D, c = ROWS[row]; PS, _ = setup(row, PMAX)
    S = sorted({2, 3} | pf(z.numerator) | pf(z.denominator) | pf(D))
    m = LAMFIELD[row][0] if row in LAMFIELD else None
    H = {p: pieces(row, p) for p in PS}; ch = [int(kr(D, p)) for p in PS]
    y2 = [H[p]['hi'] // p ** 2 % p for p in PS]
    if all(v == 0 for v in y2):
        c2 = {}; ln = {f'lam[{m}]({g[0]})': g for g in lam_gens(m, S) if any(lam(m, g, p) for p in PS[:5])} if m is not None else {}
    else:
        c2, ln = p2fit(row, PS, ch, y2, m) if m is not None else ({}, {})
    def v2(n, p):
        if n.startswith('lam'): return lamnat(m, ln[n], p, 2)
        return feat2(n, p)
    y3 = []
    for i, p in enumerate(PS):
        P = p ** 4; lift = sum(md(cf, P) * v2(n, p) for n, cf in c2.items()) % P
        w = (H[p]['hi'] - ch[i] * lift * p * p - md(c, P) * Lval(D, p) * p ** 3) % P
        assert w % p ** 3 == 0; y3.append(w // p ** 3 % p)
    return PS, S, ch, m, c2, ln, y3

def qfeatures(m, S, PS, wt, nxi):
    """wt(p) * [Re, Im of Li2_p(xi)] for the first nxi S-units xi of Q(sqrt m) with 1 - xi an S-unit"""
    names, cols = [], []
    for xi in qsunits(m, S, U=30, V=8)[:nxi]:
        ab = [li2q(xi, m, p) for p in PS]
        names += [f'ReLi2({fmtq(xi, m)})', f'ImLi2({fmtq(xi, m)})']
        cols += [[wt[j] * ab[j][0] % p for j, p in enumerate(PS)], [wt[j] * ab[j][1] % p for j, p in enumerate(PS)]]
    return names, cols

def fmtq(xi, m):
    u, v, w = xi; r = f'sqrt({m})' if v == 1 else f'{v}sqrt({m})'
    t = (f'{u}+' if u > 0 else (f'{u}' if u < 0 else '')) + r if u else r
    if u < 0: t = f'{u}+{r}'
    return t if w == 1 else f'({t})/{w}'

def basis3(row, PS, S, ch, m, ln, nxi):
    names = ['1'] + [f'q{l}q{k}' for i, l in enumerate(S) for k in S[i:]]
    cols = [[x % p for x, p in zip(ch, PS)]] + [[ch[j] * qq(l, p, 1) * qq(k, p, 1) % p for j, p in enumerate(PS)]
                                                for i, l in enumerate(S) for k in S[i:]]
    xs = sunits(S, bound=64)
    names += [f'Li2({x})' for x in xs]; cols += [[ch[j] * li2(x, p) % p for j, p in enumerate(PS)] for x in xs]
    if m is not None:
        lv = {n: [lam(m, g, p) for p in PS] for n, g in ln.items()}; nl = list(ln)
        for n in nl:
            names += [f'{n}*q{l}' for l in S] + [f'{n}^2']
            cols += [[ch[j] * lv[n][j] * qq(l, p, 1) % p for j, p in enumerate(PS)] for l in S] + [[ch[j] * lv[n][j] ** 2 % q for j, q in enumerate(PS)]]
        for i in range(len(nl)):
            for k in range(i + 1, len(nl)):
                names.append(f'{nl[i]}*{nl[k]}'); cols.append([ch[j] * lv[nl[i]][j] * lv[nl[k]][j] % p for j, p in enumerate(PS)])
        n2, c2_ = qfeatures(m, S, PS, ch, nxi); names += n2; cols += c2_
    return names, cols

def run_row_C(row, PMAX):
    import random
    buf = []
    PS, S, ch, m, c2, ln, y3 = p3data(row, PMAX)
    s, A, B, z, D, c = ROWS[row]
    best = None
    for nxi in (10, 16, 24):
        if best and best[0][1] == len(PS): break
        names0, cols0 = basis3(row, PS, S, ch, m, ln, nxi)
        fixed = [(n, c_) for n, c_ in zip(names0, cols0) if not n.startswith(('Re', 'Im'))]
        dil = [(n, c_) for n, c_ in zip(names0, cols0) if n.startswith(('Re', 'Im'))]
        random.seed(row)
        for trial in range(8):   # other choices of independent dilogarithms: keep a representation valid at every prime
            nm = [n for n, _ in fixed + dil]; cl = [c_ for _, c_ in fixed + dil]
            nm, cl = prune(nm, cl, PS)
            r = fit(PS, y3, nm, cl, min(len(PS) - 30, 3 * len(nm) + 30))
            if r and (best is None or r[1] > best[0][1]): best = (r, nm)
            if r and r[1] == len(PS): break
            random.shuffle(dil)
    r, nm = best
    head = f'  Row {row} (z={z}, chi_{D}, m={m}, c={c}, basis primes {S}, {len(PS)} primes 19<=p<{PMAX}):'
    buf.append(head)
    buf.append(f'     p^2:  S_hi/p^2 == chi*[{fmt(c2)}]   (lam -> lam^nat for the p^3 digit)')
    if r and r[1] == len(PS):
        buf.append(f'     p^3:  (S_hi - chi p^2 P2^nat - c p^3 L(3-p,chi))/p^3 == chi*[{fmt(r[0])}]   ({r[1]}/{len(PS)}; {len(nm)} independent features)')
    else:
        buf.append(f'     p^3:  NO LAW (best {r[1] if r else 0}/{len(PS)}); features: ' + ', '.join(nm))
    return buf

def partC(PMAX, out):
    out(f'C. p^3 digit of the upper half with quadratic-field dilogarithms. lam^nat = lam (1 + (1-chi_m(p)) p) mod p^2;')
    out('   basis: chi(p) * [1, q_l q_k, Li2_p(x) (x, 1-x rational S-units), lam q_l, lam^2, lam lam\', Re and Im of Li2_p(xi)')
    out('   (xi, 1-xi S-units of Q(sqrt m), computed in F_p[t]/(t^2-m))], S = primes of 6 z D; the L-value is subtracted with its full')
    out('   coefficient c. Fit on 3*(features)+30 primes, validated on all.')
    from multiprocessing import Pool
    from functools import partial
    rows = [int(r) for r in os.environ.get('ROWSC', ' '.join(map(str, LAMFIELD))).split()]
    with Pool(int(os.environ.get('JOBS', '4'))) as pool:
        for buf in pool.map(partial(run_row_C, PMAX=PMAX), rows, chunksize=1):
            for t in buf: out(t)

def partE(PMAX, out):
    out('E. L(3-p, chi_K) for the lam fields K = Q(sqrt m) as finite dilogarithms over K: fit of L(3-p,chi_K) against')
    out('   chi_K(p) * [1, q_l q_k, Li2_p(x) rational, Re and Im Li2_p(xi), xi in K], S as listed')
    for m, S in [(-2, [2, 3]), (-3, [2, 3]), (-5, [2, 3, 5]), (-11, [2, 3, 11]), (-1, [2, 3, 5]), (-7, [2, 3, 7])]:
        dm = fdisc(m)
        PS = [p for p in primerange(19, PMAX) if all(p % l for l in S) and (abs(m) == 1 or p % abs(m))]
        e = [int(kr(dm, p)) for p in PS]
        names = ['1'] + [f'q{l}q{k}' for i, l in enumerate(S) for k in S[i:]]
        cols = [[x % p for x, p in zip(e, PS)]] + [[e[j] * qq(l, p, 1) * qq(k, p, 1) % p for j, p in enumerate(PS)] for i, l in enumerate(S) for k in S[i:]]
        for x in sunits(S, 64):
            names.append(f'Li2({x})'); cols.append([e[j] * li2(x, p) % p for j, p in enumerate(PS)])
        n2, c2_ = qfeatures(m, S, PS, e, 14); names += n2; cols += c2_
        names, cols = prune(names, cols, PS)
        y = [Lval(dm, p) for p in PS]
        r = fit(PS, y, names, cols, min(len(PS) - 20, 3 * len(names) + 30))
        out(f'  K = Q(sqrt({m})), S = {S}: ' + (f'L(3-p,chi_{dm}) == chi_{dm}(p)*[{fmt(r[0])}]  ({r[1]}/{len(PS)})' if r and r[1] == len(PS)
            else f'no relation (best {r[1] if r else 0}/{len(PS)}, {len(names)} features)'))

def partD(PMAX, out):
    out('D. Row 12 (z = 1/9, chi_-3): S_hi == -(17/8) p^3 L(3-p,chi_-3), S_lo == chi p + (1/4) p^3 L (obs:halfsplit). Here the lam field')
    out('   of the s = 4 rule (field of chi) is Q(sqrt(-3)), in which 3 ramifies, so lam_-3(3) = 0 and P2 = 0; and by part E')
    out('   L(3-p,chi_-3) is itself chi_-3(p) times finite dilogarithms over Q(sqrt(-3)). Check of the uniform form of part C:')
    for t in run_row_C(12, PMAX): out(t)
    PS, S = setup(12, PMAX)
    ok = 0
    for p in PS:
        P = p ** 4; H = pieces(12, p); ch = int(kr(-3, p))
        L = Lval(-3, p)
        val = ch * (md(F(-4, 45), p) * qq(2, p, 1) ** 2 + md(F(4, 15), p) * qq(2, p, 1) * qq(3, p, 1) + md(F(4, 45), p) * li2(F(-2), p)
                    + md(F(8, 15), p) * li2q((0, 1, 1), -3, p)[0]) % p
        ok += (H['hi'] + md(F(15, 8), P) * L * p ** 3) % P == (md(F(-1, 4), P) * p ** 3 * val) % P
    out(f'   S_hi == -(15/8) p^3 L(3-p,chi_-3) - (1/4) chi p^3 [-4/45 q2^2 + 4/15 q2 q3 + 4/45 Li2(-2) + 8/15 Re Li2(sqrt(-3))]  (mod p^4): {ok}/{len(PS)}')

def partF(PMAX, out):
    out('F. Is L(3-p,chi) in the span of chi(p)*[1, q_l q_k, Li2_p(x) rational, Re/Im Li2_p(xi), xi in Q(sqrt m)] for the rows')
    out('   whose chi is not the character of Q(sqrt m)?  (If not, the coefficient c_hi = c of part C is canonical.)')
    for row in (6, 7, 8, 15, 16):
        s, A, B, z, D, c = ROWS[row]; m = LAMROWS[row][0]
        PS, _ = setup(row, PMAX); S = sorted({2, 3} | pf(z.numerator) | pf(z.denominator) | pf(D))
        ch = [int(kr(D, p)) for p in PS]
        names = ['1'] + [f'q{l}q{k}' for i, l in enumerate(S) for k in S[i:]]
        cols = [[x % p for x, p in zip(ch, PS)]] + [[ch[j] * qq(l, p, 1) * qq(k, p, 1) % p for j, p in enumerate(PS)] for i, l in enumerate(S) for k in S[i:]]
        for x in sunits(S, 64):
            names.append(f'Li2({x})'); cols.append([ch[j] * li2(x, p) % p for j, p in enumerate(PS)])
        n2, c2_ = qfeatures(m, S, PS, ch, 16); names += n2; cols += c2_
        names, cols = prune(names, cols, PS)
        nf = min(len(PS) - 20, 3 * len(names) + 30)
        r = fit(PS, [Lval(D, p) for p in PS], names, cols, nf)
        out(f'  Row {row} (chi_{D}, m={m}): best {r[1] if r else 0}/{len(PS)} primes with {len(names)} features fitted on {nf}: '
            + ('RELATION' if r and r[1] == len(PS) else 'no relation'))

def partG(PMAX, out):
    out('G. Row 12 and the quadratic transformation 3F2(1/2,1/2,1/2;1,1;4x(1-x)) = (1+x)^-1 3F2(1/2,1/4,3/4;1,1;16x(1-x)^2/(1+x)^4)')
    x = sp.symbols('x')
    for row in (12, 14, 15, 18, 19, 20):
        z = ROWS[row][3]; Z = sp.Rational(z.numerator, z.denominator)
        sols = sp.Poly(16 * x * (1 - x) ** 2 - Z * (1 + x) ** 4, x).factor_list()[1]
        rat = [f[0].as_expr() for f in sols if f[0].degree() == 1]
        vals = sorted({sp.nsimplify(4 * sp.solve(f, x)[0] * (1 - sp.solve(f, x)[0])) for f in rat}, key=str)
        out(f'  Row {row} (z={z}): rational x: ' + (', '.join(f'4x(1-x) = {v}' for v in vals) if vals else 'none (the s=2 point is irrational)'))

if __name__ == '__main__':
    args = sys.argv[1:]
    PMAX = int(args[0]) if args else 1200
    parts = args[1] if len(args) > 1 else 'ABECDFG'
    fn = os.path.join(ROOT, 'data', 'anomalous', 'outside', 'halfsplit_quadlog.txt') if parts == 'ABECDFG' else None
    fh = open(fn, 'w') if fn else None
    def out(t):
        print(t, flush=True)
        if fh: fh.write(t + '\n'); fh.flush()
    out(__doc__.split('\n')[0]); out(f'PMAX={PMAX}')
    for P in parts:
        globals()['part' + P](PMAX, out)
