"""Half-split survey for Rows 1-25 of Table tab:series of the main paper (levels 4, 3, 2; families s = 2, 3, 4).

S_p = sum_{k<p} (A k + B) a_k z^k,  a_k = (1/2)_k (1/s)_k (1-1/s)_k / k!^3,  S_p == B chi(p) p + c p^3 L(3-p, chi) (mod p^4)
(Theorem thm:main of the main paper; here A is the slope and B the constant term, as in the manuscript).
Split at h = (p-1)/2:  S_p = S_lo + S_hi,  S_lo = sum_{k<=h}.  For k > h the term has p-adic valuation v_k >= 2 (s = 3, 4)
or v_k = 3 (s = 2); write S_hi = S_mid + S_top with S_mid the terms of valuation 2 and S_top those of valuation 3.

For each row and each piece X in {hi, mid, top} we fit, on primes 19 <= p < PMAX prime to 6, z, 1-z, A, B, D, c:
  p^2 digit:  X/p^2 == chi(p) sum_l a_l q_p(l)                                        (mod p)
  p^3 digit:  (X - chi(p) p^2 sum_l a_l q_p(l)) / p^3                                   (q_p(l) taken mod p^2)
              == chi(p) [ e_0 + sum e_{lm} q_l q_m + sum_x d_x Li_{2,p}(x) ]
                 + c_0 L(3-p, chi) + sum_d c_d chi_d(p) L(3-p, chi chi_d)                (mod p)
with l over the primes dividing 6 z (1-z) D, x over an independent set of S-units with 1-x an S-unit
(S = those primes), and d over the positive fundamental discriminants supported on S (so chi chi_d is odd).
The lower half then has the complementary law S_lo == B chi p - (hi law) + c p^3 L(3-p, chi); this is checked directly.
Fits by lll_fit (scripts/fit_p2.py); a fit is accepted only if it holds at every prime of the range.
Fit on the first 3*(number of features)+30 admissible primes, validated on all admissible primes 19 <= p < PMAX (default 1200).
Usage: [JOBS=4] python3 scripts/halfsplit_survey.py [PMAX] [rows...]     output: data/anomalous/outside/halfsplit_survey.txt"""
import sys, os, math, itertools, json
from fractions import Fraction as Fr
import sympy as sp
from sympy import primerange, kronecker_symbol as kr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import lll_fit, beta
from fit_p3dilog import li2, sunits
import flint
from sympy.ntheory.modular import crt
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
F = Fr
# Row: (s, slope A, constant B, z, D of chi, c)   -- Table tab:series, Rows 1-25
ROWS = {
 1: (2, 4, 1, F(-1), -4, F(2)),        2: (2, 6, 1, F(1, 4), -4, F(-2)),     3: (2, 6, 1, F(-1, 8), -8, F(1)),
 4: (2, 42, 5, F(1, 64), -4, F(-2)),   5: (3, 5, 1, F(-9, 16), -3, F(5, 2)), 6: (3, 6, 1, F(1, 2), -3, F(-15, 4)),
 7: (3, 15, 2, F(2, 27), -4, F(-20, 9)), 8: (3, 33, 4, F(4, 125), -3, F(-78, 25)), 9: (3, 51, 7, F(-1, 16), -3, F(15, 2)),
 10: (3, 9, 1, F(-1, 80), -15, F(1, 4)), 11: (4, 20, 3, F(-1, 4), -4, F(6)), 12: (4, 8, 1, F(1, 9), -3, F(-15, 8)),
 13: (4, 28, 3, F(-1, 48), -3, F(15, 8)), 14: (4, 10, 1, F(1, 81), -8, F(-1, 3)), 15: (4, 7, 1, F(32, 81), -4, F(-10, 3)),
 16: (4, 65, 8, F(-256, 3969), -7, F(20, 3)), 17: (4, 260, 23, F(-1, 324), -4, F(10, 3)),
 18: (4, 40, 3, F(1, 2401), -3, F(-45, 392)), 19: (4, 280, 19, F(1, 9801), -11, F(-5, 24)),
 20: (4, 26390, 1103, F(1, 99 ** 4), -8, F(-5, 1089)), 21: (4, 21460, 1123, F(-1, 882 ** 2), -4, F(50, 147)),
 22: (4, 644, 41, F(-1, 25920), -20, F(1, 6)), 23: (3, 615, 53, F(-1, 1024), -3, F(15, 4)),
 24: (3, 165, 13, F(-1, 3024), -7, F(5, 18)), 25: (3, 14151, 827, F(-1, 250000), -3, F(39, 50)),
}
def md(x, M): x = Fr(x); return x.numerator * pow(x.denominator, -1, M) % M
def pf(x): return set(sp.primefactors(abs(x))) if x else set()

# ---- L(3-p, chi_D) mod p: table data/lvals/odd_D.txt, else generalized Bernoulli numbers ----
_tab = {}
def Ltab(D):
    if D not in _tab:
        fn = os.path.join(ROOT, 'data', 'lvals', f'odd_{D}.txt'); t = {}
        if os.path.exists(fn):
            for a in open(fn):
                u = a.split()
                if len(u) == 2 and u[1] != 'ERR': t[int(u[0])] = int(u[1])
        _tab[D] = t
    return _tab[D]
def Lval(D, p):
    """L(3-p, chi_D) mod p: table, else B_{p-2,chi} == (1/(fp)) sum_{a<=fp} chi(a) a^(p-2) (mod p), L = -B_{p-2,chi}/(p-2)"""
    t = Ltab(D)
    if p in t: return t[p]
    f = abs(D); n = p - 2; M = p * p
    S = sum(kr(D, a) * pow(a, n, M) for a in range(1, f * p + 1)) % M
    assert S % p == 0
    t[p] = (-(S // p) * pow(f, -1, p) * pow(n, -1, p)) % p
    return t[p]

def fdisc(m):
    """fundamental discriminant of Q(sqrt m)"""
    sq = 1
    for q, e in sp.factorint(abs(m)).items(): sq *= q ** (e // 2)
    m //= sq * sq
    return m if m % 4 == 1 else 4 * m

def fund_discs(S):
    """positive fundamental discriminants > 1 supported on S"""
    out = set()
    for r in range(1, len(S) + 1):
        for c in itertools.combinations(sorted(S), r):
            for sg in (1, -1):
                d = fdisc(sg * math.prod(c))
                if d > 1 and set(sp.primefactors(d)) == set(c): out.add(d)
    return sorted(out)

def pieces(row, p):
    s, A, B, z, D, c = ROWS[row]; P = p ** 4; h = (p - 1) // 2
    zz = md(z, P); al = (F(1, 2), F(1, s), F(s - 1, s))
    a = 1; v = 0; out = {'lo': 0, 'mid': 0, 'top': 0}
    for k in range(p):
        t = (A * k + B) * a % P
        out['lo' if k <= h else ('mid' if v == 2 else 'top')] += t
        if k <= h: assert v <= 1
        else: assert v >= 2 and (s != 2 or v == 3)
        if k < p - 1:
            for x in al:
                num = x.numerator + k * x.denominator
                if num % p == 0: v += 1
                a = a * num * pow(x.denominator, -1, P) % P
            a = a * pow((k + 1) ** 3, -1, P) * zz % P
    out = {k: w % P for k, w in out.items()}
    out['hi'] = (out['mid'] + out['top']) % P
    return out

def check_top(row, p):
    """lem:halftop: for p - j in the top range (all three Pochhammer symbols divisible by p),
    a_{p-j} == -mu_s p^3 / (j^3 a_j) (mod p^4), mu_s = (s-1)/(2 s^2); and the top range is exactly 1 <= j <= floor(p/s).
    Returns (number of j checked, all ok)."""
    s = ROWS[row][0]; P = p ** 4; al = (F(1, 2), F(1, s), F(s - 1, s)); mu = F(s - 1, 2 * s * s)
    a = [1]; v = [0]
    for k in range(p - 1):
        t = a[-1]; vv = v[-1]
        for x in al:
            num = x.numerator + k * x.denominator
            vv += (num % p == 0); t = t * num * pow(x.denominator, -1, P) % P
        a.append(t * pow((k + 1) ** 3, -1, P) % P); v.append(vv)
    top = [p - k for k in range(p) if v[k] == 3]
    ok = sorted(top) == list(range(1, p // s + 1))
    for j in top:
        ok &= (a[p - j] + md(mu, P) * p ** 3 * pow(j ** 3 * a[j], -1, P)) % P == 0
    return len(top), ok

def setup(row, PMAX):
    s, A, B, z, D, c = ROWS[row]
    bad = {2, 3} | pf(z.numerator) | pf(z.denominator) | pf((1 - z).numerator) | pf(A) | pf(B) | pf(D) | pf(c.numerator) | pf(c.denominator)
    PS = [p for p in primerange(19, PMAX) if p not in bad]
    S = sorted({2, 3} | pf(z.numerator) | pf(z.denominator) | pf((1 - z).numerator) | pf(D))
    return PS, S

def qq(l, p, k=2): return (pow(l, p - 1, p ** (k + 1)) - 1) // p % p ** k

def feat2(n, p):
    """mod p^2 value of a p^2-digit feature: q_p(l) or the unit-log coefficient beta_k (qlog lift)"""
    if n[0] == 'q': return qq(int(n[1:]), p, 2)
    from fit_p3log import qlog
    from fit_p2 import fund_unit
    k = int(n[1:]); x, y = fund_unit(k); return qlog(x, y, 1, k, p)[1]

def relations(cols, ps, K=None):
    """integer relations sum c_j f_j(p) == 0 mod p (all p in ps) among the columns"""
    M = math.prod(ps); K = K or M; n = len(cols)
    w = [int(crt(ps, [x % p for x, p in zip(col, ps)])[0]) for col in cols]
    Bm = [[1 if i == j else 0 for j in range(n)] + [K * w[i]] for i in range(n)]; Bm.append([0] * n + [K * M])
    L = flint.fmpz_mat(Bm).lll(); out = []
    for i in range(L.nrows()):
        r = [int(L[i, j]) for j in range(n + 1)]
        if r[-1] == 0 and any(r[:n]) and max(abs(x) for x in r[:n]) < 10 ** 8: out.append(r[:n])
    return out

def prune(names, cols, ps, nrel=None):
    """drop features until no relation (found on the first nrel primes, valid on all primes) remains"""
    names, cols = list(names), list(cols)
    nrel = nrel or min(len(ps), 2 * len(names) + 30)
    while True:
        rels = [r for r in relations([c[:nrel] for c in cols], ps[:nrel])
                if all(sum(x * c[i] for x, c in zip(r, cols)) % p == 0 for i, p in enumerate(ps))]
        if not rels: return names, cols
        M = sp.Matrix(rels).rref()[0]          # one pivot feature per independent relation, dropped together
        drop = set()
        for i in range(M.rows):
            nz = [j for j in range(M.cols) if M[i, j] != 0]
            if nz: drop.add(max(nz))
        names = [n for j, n in enumerate(names) if j not in drop]; cols = [c for j, c in enumerate(cols) if j not in drop]

def fit(ps, ys, names, cols, nfit=None):
    """fit y == sum coef_j f_j on the first nfit primes, validate on all; returns (coef, ok, n) or None"""
    nfit = nfit or len(ps)
    sol = lll_fit(list(zip(ps[:nfit], ys[:nfit])), [c[:nfit] for c in cols])
    if not sol: return None
    best = None
    for b in sorted(sol, key=lambda v: max(abs(x) for x in v)):
        den = b[-1]; coef = {n: Fr(x, den) for n, x in zip(names, b[:-1]) if x}
        ok = 0
        for i, p in enumerate(ps):
            if any(cf.denominator % p == 0 for cf in coef.values()): continue
            val = sum(md(cf, p) * cols[names.index(n)][i] for n, cf in coef.items()) % p
            ok += (val == ys[i] % p)
        if best is None or ok > best[1]: best = (coef, ok, len(ps))
        if ok == len(ps): break
    return best

def fmt(coef):
    if not coef: return '0'
    return ' + '.join(f'({v})*{k}' for k, v in coef.items())

def lam_gens(m, S):
    """for each l in S split or ramified in Q(sqrt m): (l, (u, v, w), e) with N((u + v sqrt m)/w) = +-l^e, e minimal"""
    w = 2 if m % 4 == 1 else 1; out = []
    for l in S:
        if kr(fdisc(m), l) == -1: continue
        best = None
        for e in range(1, 5):
            for v in range(1, 12):
                for u in range(0, 40):
                    if w == 2 and (u - v) % 2: continue
                    N = (u * u - m * v * v)
                    if N % (w * w): continue
                    if abs(N // (w * w)) == l ** e and math.gcd(u, v) in (1, 2): best = (u, v, w); break
                if best: break
            if best: out.append((l, best, e)); break
    return out

def lam(m, g, p, k=1):
    from fit_p3log import qlog
    l, (u, v, w), e = g
    return qlog(u, v, w, m, p)[1] * pow(e, -1, p ** k) % p ** k

MS = [m for m in range(-60, 61) if m not in (0, 1) and all(x == 1 for x in sp.factorint(abs(m)).values())
      and max(sp.primefactors(abs(m)) + [2]) < 19]

def survey(row, PMAX=1200, out=print):
    s, A, B, z, D, c = ROWS[row]
    PS, S = setup(row, PMAX)
    H = {p: pieces(row, p) for p in PS}
    ch = {p: kr(D, p) for p in PS}
    def nf(names): return min(len(PS) - 40, 3 * len(names) + 30)
    for p in PS:   # the full law (Theorem thm:main)
        tot = (H[p]['lo'] + H[p]['hi']) % p ** 4
        assert (tot - B * ch[p] * p - md(c, p ** 4) * Lval(D, p) * p ** 3) % p ** 4 == 0, (row, p)
    # p^2 features: chi q_l, chi beta_k
    q2 = {f'q{l}': [ch[p] * qq(l, p, 1) % p for p in PS] for l in S}
    bk = [k for k in range(2, 400) if all(e == 1 for e in sp.factorint(k).values()) and set(sp.primefactors(k)) <= set(S)]
    q2.update({f'b{k}': [ch[p] * beta(k, p) % p for p in PS] for k in bk})
    q2names, q2cols = prune(list(q2), list(q2.values()), PS)
    # p^3 features: chi (1, q_l q_m, Li_2(x)) and L-values
    mon = [(f'q{l}q{m}', l, m) for i, l in enumerate(S) for m in S[i:]]
    xs = sunits(S, bound=int(os.environ.get('SBOUND', '64')))
    f3names = ['1'] + [n for n, _, _ in mon] + [f'Li({x})' for x in xs]
    f3cols = [[ch[p] % p for p in PS]] + [[ch[p] * qq(l, p, 1) * qq(m, p, 1) % p for p in PS] for _, l, m in mon] \
        + [[ch[p] * li2(x, p) % p for p in PS] for x in xs]
    f3names, f3cols = prune(f3names, f3cols, PS)
    Lnames = ['L(chi)']; Lcols = [[Lval(D, p) for p in PS]]
    for d in fund_discs(S):
        Dt = fdisc(D * d)
        if Dt >= 0 or Dt == D or not (Ltab(Dt) or abs(Dt) <= 120): continue
        Lnames.append(f'chi{d}(p)L(chi{Dt})'); Lcols.append([kr(d, p) * Lval(Dt, p) % p for p in PS])
    out(f'Row {row}: s={s}, ({A}n+{B}) z={z}, chi_{D}, c={c};  S={S};  {len(PS)} primes 19<=p<{PMAX}')
    tc = [check_top(row, p) for p in PS]
    out(f'  lem:halftop (a_(p-j) == -mu_s p^3/(j^3 a_j) mod p^4, top range = 1<=j<=p/s): '
        f'{sum(t[1] for t in tc)}/{len(PS)} primes, {sum(t[0] for t in tc)} terms')
    res = {'row': row, 'nprimes': len(PS), 'z': str(z), 'D': D, 'c': str(c)}
    for piece in (['hi'] if s == 2 else ['hi', 'mid', 'top']):
        X = {p: H[p][piece] for p in PS}
        assert all(X[p] % p ** 2 == 0 for p in PS)
        y2 = [X[p] // p ** 2 % p for p in PS]
        lamF = None
        if all(v == 0 for v in y2): c2 = {}
        else:
            r = fit(PS, y2, q2names, q2cols, nf(q2names)); c2 = r[0] if r and r[1] == len(PS) else None
            if c2 is None:   # one extra weight-one constant: Im log_p of a prime of Q(sqrt m)
                for m in MS:
                    gs = lam_gens(m, S)
                    if not gs: continue
                    ln = [f'lam[{m}]({g[0]})' for g in gs]
                    lc = [[ch[p] * lam(m, g, p) % p for p in PS] for g in gs]
                    nn, cc = prune(q2names + ln, q2cols + lc, PS)
                    if not any(n.startswith('lam') for n in nn): continue
                    r = fit(PS, y2, nn, cc, nf(nn))
                    if r and r[1] == len(PS) and any(k.startswith('lam') for k in r[0]):
                        c2 = r[0]; lamF = (m, {f'lam[{m}]({g[0]})': g for g in gs}); break
        if c2 is None:
            out(f'  {piece}: p^2 digit: NO LAW'); res[piece] = 'no p2 law'; continue
        def v2(n, p):
            if n.startswith('lam'): return lam(lamF[0], lamF[1][n], p, 2)
            return feat2(n, p)
        y3 = []
        for p in PS:
            P = p ** 4
            lift = sum(md(cf, P) * v2(n, p) for n, cf in c2.items()) % P
            w = (X[p] - ch[p] * lift * p * p) % P
            assert w % p ** 3 == 0
            y3.append(w // p ** 3 % p)
        names = f3names + Lnames; cols = f3cols + Lcols
        if lamF:   # products of the extra constant with q_l and itself
            for n, g in lamF[1].items():
                lv = {p: lam(lamF[0], g, p) for p in PS}
                names += [f'{n}*q{l}' for l in S] + [f'{n}^2']
                cols += [[ch[p] * lv[p] * qq(l, p, 1) % p for p in PS] for l in S] + [[ch[p] * lv[p] ** 2 % p for p in PS]]
            names, cols = prune(names, cols, PS)
        r = fit(PS, y3, names, cols, nf(names))
        p2s = f'p^2 = chi*[{fmt(c2)}]' + ('  (lam[m](l) = (1/e) sqrt(m)-coefficient of log_p(alpha^(p^2-1))/(p(p+1)), alpha = (u+v sqrt m)/w of norm +-l^e: '
               + ', '.join(f'l={g[0]}: (u,v,w)={g[1]}, e={g[2]}' for g in lamF[1].values()) + ')' if lamF else '')
        if not r or r[1] < len(PS):
            out(f'  {piece}: {p2s};  p^3: NO LAW ({r[1] if r else 0}/{len(PS)}) in {len(names)} features')
            res[piece] = {'p2': {k: str(v) for k, v in c2.items()}, 'p3': None, 'm': lamF and lamF[0], 'p3_best': f'{r[1] if r else 0}/{len(PS)}'}
            continue
        c3 = r[0]
        Lpart = {k: v for k, v in c3.items() if k.startswith('L(') or k.startswith('chi')}
        rest = {k: v for k, v in c3.items() if k not in Lpart}
        out(f'  {piece}: {p2s}')
        out(f'         p^3 = chi*[{fmt(rest)}]  +  {fmt(Lpart)}    ({r[1]}/{r[2]})')
        res[piece] = {'p2': {k: str(v) for k, v in c2.items()}, 'p3': {k: str(v) for k, v in c3.items()}, 'm': lamF and lamF[0]}
        if piece == 'hi':   # lower half: complementary law, checked directly
            ok = 0
            for i, p in enumerate(PS):
                P = p ** 4
                lift = sum(md(cf, P) * v2(n, p) for n, cf in c2.items()) % P
                d3 = sum(md(cf, p) * cols[names.index(n)][i] for n, cf in c3.items()) % p
                hi = (ch[p] * lift * p * p + d3 * p ** 3) % P
                ok += (B * ch[p] * p + md(c, P) * Lval(D, p) * p ** 3 - hi - H[p]['lo']) % P == 0
            cL = c3.get('L(chi)', Fr(0)); aux = {k: str(v) for k, v in Lpart.items() if k != 'L(chi)'}
            res['lo_ok'] = ok; res['L_in_hi'] = str(cL); res['aux'] = aux
            out(f'  lo: S_lo == B chi p - (hi law) + c p^3 L(3-p,chi): {ok}/{len(PS)}')
            out(f'  => L(3-p,chi) in hi: {cL} of c={c} ({"all" if cL == c else ("none" if cL == 0 else "part")});'
                f' auxiliary L-terms moving: {aux or "none"}; q/Li part moving: {"yes" if (c2 or rest) else "none"}')
    return res

def extras(PMAX, out=print):
    """(i) s = 2: by lem:halftop(c) the half laws are congruences for truncated upside-down series mod p;
    check  U_h = sum_{j=1}^h (A j - B) (64/z)^j / (j^3 C(2j,j)^3)  ==  (8/z) c_hi L-part  (mod p)  directly.
    (ii) the constant lam[-2](3) is not in the span of eps(p) q_p(l), l = 2, 3, 5, eps over the 16 characters
    of conductor dividing 120 (lll fit fails on held-out primes)."""
    from fit_p3log import qlog
    targets = {1: lambda p: 0, 2: lambda p: -2 * Lval(-4, p), 3: lambda p: Lval(-8, p) - md(F(kr(8, p), 2), p) * Lval(-4, p),
               4: lambda p: -2 * Lval(-4, p)}
    for row, tg in targets.items():
        s_, A, B, z, D, c = ROWS[row]; PS, S = setup(row, PMAX); ok = 0
        for p in PS:
            h = (p - 1) // 2; x = md(64 / z, p); U = 0; cj = 1; xj = 1
            for j in range(1, h + 1):
                cj = cj * (2 * j) * (2 * j - 1) * pow(j * j, -1, p) % p; xj = xj * x % p
                U += (A * j - B) * xj * pow(j ** 3 * cj ** 3, -1, p)
            ok += (U - md(8 / z, p) * tg(p)) % p == 0
        out(f'  Row {row}: sum_(j<=h) ({A}j-{B}) ({64 / z})^j/(j^3 C(2j,j)^3) == (8/z) * [S_hi/p^3 law]  (mod p): {ok}/{len(PS)}')
    PS = [p for p in primerange(19, PMAX)]
    y = [qlog(1, 1, 1, -2, p)[1] % p for p in PS]
    names, cols = [], []
    for e in [1, -4, 8, -8, -3, 12, -24, 24, 5, -20, -15, 60, 40, -40, -120, 120]:
        for l in (2, 3, 5):
            names.append(f'chi{e}q{l}'); cols.append([(kr(e, p) if e != 1 else 1) * qq(l, p, 1) % p for p in PS])
    r = fit(PS, y, names, cols, 3 * len(names) + 30)
    out(f'  lam[-2](3) in span of eps(p) q_p(l) (48 features): best fit {r[1] if r else 0}/{len(PS)} primes -> {"law" if r and r[1] == len(PS) else "no"}')

def _one(r, PMAX):
    buf = []; res = survey(r, PMAX, out=buf.append); return buf, res

if __name__ == '__main__':
    args = [a for a in sys.argv[1:]]
    PMAX = int(args[0]) if args else 1200
    rows = [int(a) for a in args[1:]] or sorted(ROWS)
    fn = os.path.join(ROOT, 'data', 'anomalous', 'outside', 'halfsplit_survey.txt') if not args[1:] else None
    fh = open(fn, 'w') if fn else None
    def out(t):
        print(t, flush=True)
        if fh: fh.write(t + '\n'); fh.flush()
    out(__doc__.split('\n')[0]); out(f'PMAX={PMAX}')
    from multiprocessing import Pool
    from functools import partial
    with Pool(int(os.environ.get('JOBS', '4'))) as pool:
        done = pool.map(partial(_one, PMAX=PMAX), rows, chunksize=1)
    allres = []
    for buf, res in done:
        for t in buf: out(t)
        allres.append(res)
    if not args[1:]:
        out('Extras'); extras(PMAX, out=out)
    if fh: json.dump(allres, open(fn.replace('.txt', '.json'), 'w'), indent=1)
