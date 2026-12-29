"""Certified X_inf(z; p0) and unit exponents y for L8 and (17,6,72) (sec/families.tex, prop:L8f72cert).

Replaces the floating-point inputs of cor:L8y0 (1/160, 1/156832), thm:L8m800y0 (1/800) and obs:f72ynum /
thm:f72y39168 ((17,6,72), p0 fixed at -1/64) by proved enclosures.  Method of prop:xinfcert (x-series, not q-series):

  family (a,b,c):  r_k(v) = f(k+v) r_{k-1} - g(k+v) r_{k-2},  r_{-1}=0, r_0=1, truncated after v^2,
      f(s) = 2(2s-1)(a s^2 - a s + b)/s^3,   g(s) = 4c(s-1)(2s-1)(2s-3)/s^3,
  L8 = (12,4,32), (17,6,72) = (17,6,72); P(z) = 1 - 4az + 16cz^2 = (1-l1 z)(1-l2 z), l1 < l2.
  S_j = sum_k r_k^(j) z^k,  I_ji = sum_k r_k^(j) z^(k+1)/(k+1)^i,  l = log|z|,  lq = l + S_1/S_0 = log|q(tau_z)|,
  E1 = 2 I01,  E2 = 2 I01 S1/S0 + 2 I02 - 2 I11,
  E3 = E2 lq - E1 lq^2/2 + (l^2 I01 - 2 l I02 + 2 I03) + 2 (l I11 - I12) + 2 I21,
  X_inf(z; p0) = k_z (E2 - (E3 - p0)/lq),  k_z = 2 c B z / sqrt(P(z)).
  c = 1 (thm:L8archlog2, resp. thm:f72arch64); p0 is solved from X_inf(z0; p0) = log W_{z0} at z0 = 1/64 (L8),
  resp. z0 = -1/64 ((17,6,72)); then y = (X_inf - b_inf(W_z)) / b_inf(u_m).

Tail: with S_k = r_k - l1 r_{k-1}, N_k = max(||S_k||, (l2-l1)||r_{k-1}||) (||.|| = sum of |v^j-coefficients|),
N_k <= max(l2, Lam(k)) N_{k-1}, Lam = ||f - l1|| + ||l1 f - l1^2 - g||/(l2-l1), and Lam(s) <= l2 for all real
s >= KT+1 is checked by exact Sturm sequences (sympy).  So ||r_k|| <= l2^(k+1-KT) N_KT/(l2-l1) for k >= KT, and
every tail beyond K terms is below that geometric bound at ratio l2|z| < 1.
Segment checks: F0 = S_0 > 0 on [0, z] (lower bound 1 - sum |r_k^(0)| |z|^k off the k=0 term, or positivity of
the coefficients for z > 0), and |q(x)| <= |x| exp(sum |r_k^(1)| |z|^k / min F0) < |q_u| (the radius of the
q-expansion of x, at the poles u), so x(q(x)) = x along the segment and lq is log|q(tau_z)| for the tau_z of the paper.
Ball arithmetic (python-flint, arb) at PREC bits; rationals are exact.  Usage:
  python3 -I scripts/certify_l8_f72/certify_y.py  -> data/anomalous/families/certify_l8_f72/certify_y.txt
"""
import os, re, sys, json
from fractions import Fraction as Fr
import sympy as sp
from flint import arb, ctx

PREC = int(os.environ.get('PREC', 2400))
ctx.prec = PREC
KT = 200
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
def A(q): q = Fr(q); return arb(q.numerator) / arb(q.denominator)
def log10ub(x):                    # upper bound for log10 of a nonnegative ball's upper end
    u = abs(x).upper()
    return float((u.log() / arb(10).log()).mid()) if u > 0 else -1e9

FAM = {
  'L8': dict(abc=(12, 4, 32), l=(16, 32), K=1300, z0=Fr(1, 64), logW0=('rat', {2: Fr(-1)}),
             qu=arb.pi() * arb(2).sqrt() / 2,          # |q_u| = exp(-2 pi Im u_-) = exp(-pi sqrt2/2)
             lqcheck={Fr(1, 64): -arb.pi() * arb(6).sqrt() / 2},   # tau_{1/64} = sqrt(-6)/4
             pts=[]),
  '(17,6,72)': dict(abc=(17, 6, 72), l=(32, 36), K=1400, z0=Fr(-1, 64), logW0=('rat', {2: Fr(3)}),
             qu=2 * arb.pi() / arb(6).sqrt(),          # u_+ = i/sqrt6 in tau' = tau + 1/2: |q_u| = exp(-2 pi/sqrt6)
             lqcheck={Fr(-1, 64): -arb.pi() * arb(2).sqrt()},      # tau_{-1/64} = 1/2 + i/sqrt2
             pts=[]),
}
fc = json.load(open(os.path.join(ROOT, 'data/anomalous/fit_cm.json')))
RAT = {r['i']: r for r in json.load(open(os.path.join(ROOT, 'data/anomalous/fit_p3dilog.json')))}
QUAD = {r['i']: r for r in json.load(open(os.path.join(ROOT, 'data/anomalous/fit_quadsub_all.json')))}
# fundamental units u_m (as in the paper): m -> (c0, c1) with u = c0 + c1 sqrt m
UNIT = {('L8', Fr(1, 160)): (5, Fr(1, 2), Fr(-1, 2)), ('L8', Fr(1, 800)): (6, 5, 2),
        ('L8', Fr(1, 156832)): (29, Fr(5, 2), Fr(1, 2)), ('L8', Fr(-1, 1568)): (2, 1, 1), ('L8', Fr(-1, 32)): None,
        ('(17,6,72)', Fr(1, 144)): (3, 2, 1), ('(17,6,72)', Fr(1, 2736)): (57, -151, 20),
        ('(17,6,72)', Fr(1, 24336)): (3, 2, 1), ('(17,6,72)', Fr(-1, 288)): (2, 1, 1),
        ('(17,6,72)', Fr(-1, 39168)): (17, -4, 1)}
for e in fc:
    fam = 'L8' if e['fam'].startswith('L8') else e['fam']
    if fam not in FAM: continue
    z = Fr(e['z'])
    if fam == 'L8' and z == Fr(-1, 32): continue        # on the circle |x| = 1/32 of the x-series; not used here
    FAM[fam]['pts'].append(dict(z=z, B=e['B'], i=e['i']))

x_ = sp.Symbol('x')
def bW(i):
    """log W (rational W) or b_inf(W) = sum co (log|e(sqrt m)| - log|e(-sqrt m)|)/(2 sqrt m) (quadratic W)."""
    if i in RAT:
        return 'rat', sum((A(v) * arb(int(k[1:])).log() for k, v in RAT[i]['W'].items()), arb(0)), 1
    tot = arb(0); mm = None
    for key, co in QUAD[i]['terms'].items():
        mm = int(re.search(r'\[(-?\d+)\]', key).group(1)); P = sp.Poly(sp.sympify(key.split('=', 1)[1]), x_)
        r = arb(mm).sqrt()
        ev = lambda s: sum((A(Fr(int(sp.Rational(cf).p), int(sp.Rational(cf).q))) * s ** int(d[0]) for d, cf in P.terms()), arb(0))
        tot += A(Fr(co)) * (abs(ev(r)).log() - abs(ev(-r)).log())
    return 'quad', tot / (2 * arb(mm).sqrt()), mm

out = []
def say(*a):
    s = ' '.join(str(t) for t in a); print(s, flush=True); out.append(s)
say(f'PREC {PREC} bits, KT {KT}')
RESULT = {}
for name, F in FAM.items():
    a, b, c = F['abc']; l1, l2 = F['l']; K = F['K']; beta = l2 - l1
    assert sp.expand((1 - l1 * x_) * (1 - l2 * x_) - (1 - 4 * a * x_ + 16 * c * x_ ** 2)) == 0
    s = sp.Symbol('s'); v = sp.Symbol('v')
    fs = 2 * (2 * s - 1) * (a * s ** 2 - a * s + b) / s ** 3; gs = 4 * c * (s - 1) * (2 * s - 1) * (2 * s - 3) / s ** 3
    # ---- Taylor coefficients in v of f(k+v), g(k+v), exact
    fsym = [sp.together(sp.diff(fs, s, j) / sp.factorial(j)) for j in range(3)]
    gsym = [sp.together(sp.diff(gs, s, j) / sp.factorial(j)) for j in range(3)]
    def coef(expr, k):
        nu, de = sp.fraction(expr)
        return Fr(int(nu.subs(s, k)), int(de.subs(s, k)))
    # exact recurrence to KT
    R = [[Fr(1), Fr(0), Fr(0)]]; prev = [Fr(0)] * 3
    for k in range(1, KT + 1):
        fk = [coef(fsym[j], k) for j in range(3)]; gk = [coef(gsym[j], k) for j in range(3)]
        cur = R[-1]
        new = [sum(fk[i] * cur[j - i] for i in range(j + 1)) - sum(gk[i] * prev[j - i] for i in range(j + 1)) for j in range(3)]
        prev = cur; R.append(new)
    nrm = lambda p: sum(abs(u) for u in p)
    NK = max(nrm([R[KT][j] - l1 * R[KT - 1][j] for j in range(3)]), beta * nrm(R[KT - 1]))
    # ---- Sturm check: Lam(s) <= l2 for real s >= KT+1
    ph = [fsym[0] - l1, fsym[1], fsym[2]]; ps = [sp.together(l1 * fsym[0] - l1 ** 2 - gsym[0]), sp.together(l1 * fsym[1] - gsym[1]), sp.together(l1 * fsym[2] - gsym[2])]
    def sgn(h):
        nu, de = sp.fraction(sp.together(h))
        for Pp in (sp.Poly(nu, s), sp.Poly(de, s)):
            rr = sp.real_roots(Pp)
            if rr and max(rr) >= KT + 1: raise SystemExit('sign change in a Taylor coefficient')
        return sp.sign(h.subs(s, KT + 1))
    Lam = sum(sgn(h) * h for h in ph) + sum(sgn(h) * h for h in ps) / beta
    Dd = sp.together(l2 - Lam); nu, de = sp.fraction(Dd)
    for Pp in (sp.Poly(nu, s), sp.Poly(de, s)):
        if [r for r in sp.real_roots(Pp) if r >= KT + 1]: raise SystemExit('Lam > l2 somewhere')
    assert Dd.subs(s, KT + 1) > 0
    say(f'== {name} (a,b,c)=({a},{b},{c}), P(z)=(1-{l1}z)(1-{l2}z); Sturm: Lam(s) <= {l2} for s >= {KT+1} '
        f'(Lam({KT+1}) = {float(Lam.subs(s, KT+1)):.6f}); N_KT ~ 10^{float(sp.log(sp.Rational(NK.numerator, NK.denominator), 10)):.1f}; K = {K}')
    # ---- balls beyond KT
    rb = [[A(u) for u in p] for p in R]
    for k in range(KT + 1, K + 1):
        fk = [A(coef(fsym[j], k)) for j in range(3)]; gk = [A(coef(gsym[j], k)) for j in range(3)]
        cur = rb[-1]; prv = rb[-2]
        rb.append([sum((fk[i] * cur[j - i] for i in range(j + 1)), arb(0)) - sum((gk[i] * prv[j - i] for i in range(j + 1)), arb(0)) for j in range(3)])
    NKb = A(NK)
    def tail(zabs):                 # bound for sum_{k>K} ||r_k|| |z|^k
        rho = l2 * zabs
        assert rho < 1
        return NKb / beta * A(l2) ** (1 - KT) * A(rho) ** (K + 1) / (1 - A(rho))
    pts = {}
    for P in F['pts']:
        z = P['z']; za = abs(z); zb = A(z); T = tail(za); err = arb(0, T.upper())
        Sv = [sum((rb[k][j] * zb ** k for k in range(K + 1)), arb(0)) + err for j in range(3)]
        Iv = {}
        for j, i in [(0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (2, 1)]:
            Iv[(j, i)] = sum((rb[k][j] * zb ** (k + 1) / A(k + 1) ** i for k in range(K + 1)), arb(0)) + arb(0, (T * A(za)).upper())
        # segment checks
        absS = [sum((abs(rb[k][j]) * A(za) ** k for k in range(1, K + 1)), arb(0)) + T for j in range(3)]
        if z > 0 and all(rb[k][0] > 0 for k in range(1, K + 1)):
            m0 = 1 - T                     # F0(x) >= 1 - tail on [0, z]
        else:
            m0 = 1 - absS[0]
        assert m0 > 0, 'F0 lower bound fails'
        qmax = A(za) * (absS[1] / m0).exp()
        assert qmax < (-F['qu']).exp(), 'q(x) may leave the disc of the q-expansion of x'
        l = A(za).log(); S0, S1 = Sv[0], Sv[1]
        lq = l + S1 / S0
        E1 = 2 * Iv[(0, 1)]
        E2 = 2 * Iv[(0, 1)] * S1 / S0 + 2 * Iv[(0, 2)] - 2 * Iv[(1, 1)]
        E3 = E2 * lq - E1 * lq ** 2 / 2 + (l ** 2 * Iv[(0, 1)] - 2 * l * Iv[(0, 2)] + 2 * Iv[(0, 3)]) + 2 * (l * Iv[(1, 1)] - Iv[(1, 2)]) + 2 * Iv[(2, 1)]
        kz = 2 * c * P['B'] * zb / A(1 - 4 * a * z + 16 * c * z * z).sqrt()
        pts[z] = dict(lq=lq, E2=E2, E3=E3, kz=kz, i=P['i'], m0=m0, qmax=qmax, T=T)
    # ---- p0 from z0
    z0 = F['z0']; Q0 = pts[z0]
    lw0 = sum((A(v_) * arb(p).log() for p, v_ in F['logW0'][1].items()), arb(0))
    p0 = Q0['E3'] - Q0['lq'] * (Q0['E2'] - lw0 / Q0['kz'])
    for zc, val in F['lqcheck'].items():
        say(f'  check tau: |log|q(tau_z)| - exact| < 10^{log10ub(pts[zc]["lq"] - val):.1f} at z = {zc}')
    if name == 'L8':
        ref = arb.const_catalan() / 2; refn = 'L(chi_-4,2)/2 (Catalan/2)'
    else:
        ref = A(Fr(5, 8)) * (arb(2).zeta(A(Fr(1, 3))) - arb(2).zeta(A(Fr(2, 3)))) / 9; refn = '(5/8) L(chi_-3,2)'
    say(f'  p0 from X_inf({z0}; p0) = log W = {F["logW0"][1]} (c = 1): radius 10^{log10ub(arb(0, p0.rad())):.1f}; |p0 - {refn}| < 10^{log10ub(p0 - ref):.1f}')
    res = {}
    for z, Q in sorted(pts.items(), key=lambda t: -abs(t[0])):
        X = Q['kz'] * (Q['E2'] - (Q['E3'] - p0) / Q['lq'])
        kind, tg, mm = bW(Q['i'])
        extra = f'min F0 on segment > {float(Q["m0"].lower()):.3f}, |q| < {float(Q["qmax"].upper()):.4f}, tail < 10^{log10ub(Q["T"]):.0f}'
        if kind == 'rat':
            d = X - tg
            say(f'  {str(z):>10} rational : |X_inf - log W_z| < 10^{log10ub(d):.1f}   [{extra}]')
            res[str(z)] = dict(kind='rational', bound=log10ub(d))
        else:
            u = UNIT.get((name, z))
            if u is None:
                say(f'  {str(z):>10} quadratic (m={mm}): X_inf = {X.str(20, radius=False)} (no unit bound printed)   [{extra}]')
                continue
            m_, c0, c1 = u; assert m_ == mm
            su = arb(m_).sqrt(); uu = A(c0) + A(c1) * su; uc = A(c0) - A(c1) * su
            bu = (abs(uu).log() - abs(uc).log()) / (2 * su)
            yv = (X - tg) / bu
            say(f'  {str(z):>10} quadratic (m={mm}): |y| < 10^{log10ub(yv):.1f}   [{extra}]')
            res[str(z)] = dict(kind='quadratic', m=mm, ybound=log10ub(yv))
    RESULT[name] = dict(p0_minus_ref=log10ub(p0 - ref), points=res)
d = os.path.join(ROOT, 'data/anomalous/families/certify_l8_f72'); os.makedirs(d, exist_ok=True)
open(os.path.join(d, 'certify_y.txt'), 'w').write('\n'.join(out) + '\n')
json.dump(RESULT, open(os.path.join(d, 'certify_y.json'), 'w'), indent=1)
