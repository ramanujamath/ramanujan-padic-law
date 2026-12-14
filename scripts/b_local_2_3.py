"""Step (B) at l = 2, 3 for the eight (10,3,9) series: geometry of the supersingular annulus, horizontal
sections there, the transported CM pairings s = Trd(alpha_u alpha_tau), and a comparison of the local
formula c_l = -(6Bz/s(tau)) sum_u sigma_u w_l(tau,u) tr(J_u J_tau) (prop:Bl23, lem:annulusN) with ord_l W_z,
sign included; the same formula with w = m_l is checked at l = 5, 11.

Notation as in notes/proof_sketch/anomalous_series_draft.tex, Proposition prop:Bl511 and the remark after it.
  l = 2: annulus A_2 = {0 < ord_2(t-1) < 3}, coordinate X = t-1, monodromy of order 3 (exponents 1/3, 2/3).
  l = 3: annulus A_3 = {0 < ord_3(1/t) < 2}, coordinate X = 1/t, monodromy of order 4 (exponents 1/4, 3/4).
Horizontal sections are X^a * (two-sided Laurent series), computed exactly with Fractions; the connection
constant is fixed by killing the dominant forward solution, and the backward half then decays (printed).
lambda_tau (the second CM eigenline, d/dt convention) is recognised in Q(t_tau) by lindep at 310 digits,
as in scripts/b_local_5_11.py; that is the only numerical identification.  Runtime: a few minutes.
"""
import json, os, sys, importlib.util
from fractions import Fraction as F
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('bl', os.path.join(HERE, 'b_local_5_11.py'))
bl = importlib.util.module_from_spec(spec); spec.loader.exec_module(bl)
mp, pari = bl.mp, bl.pari
OUT = os.path.join(HERE, '..', 'data', 'anomalous', 'b_local')
PREC = 90
# (z, B, ord_2 W_z, ord_3 W_z) from scripts/g1z_padic_check.py SERIES
SER = [('1/54', 5, F(-1), F(1, 2)), ('1/100', 16, F(2), F(0)), ('-1/12', 8, F(2), F(0)), ('1/324', 80, F(-2), F(1)),
       ('-1/108', 56, F(-2), F(2)), ('-1/2700', 1976, F(-2), F(-4)), ('-1/24300', 22568, F(10), F(6)),
       ('1/39204', 9520, F(2), F(-5, 2))]
POLES = {'u0': (F(-1, 3), F(3, 2), -3), 'u1': (F(1, 3), F(-3, 2), -12)}   # t, lambda, discriminant

# ---------- lambda_tau ----------
def robust_solve(r):
    def newton(tau, its):
        for _ in range(its):
            if mp.im(tau) < 0.03: return None
            st = (bl.tfun(tau) - r) / mp.diff(bl.tfun, tau)
            if abs(st) > 0.1: st = st * 0.1 / abs(st)
            tau -= st
            if abs(st) < mp.mpf(10) ** (-mp.mp.dps + 15): return tau
        return None
    dps = mp.mp.dps; mp.mp.dps = 30; best = None
    for x in [i / 12 for i in range(-6, 7)]:
        for y in [0.08, 0.15, 0.3, 0.6]:
            tt = newton(mp.mpc(x, y), 80)
            if tt is not None and abs(bl.tfun(tt) - r) < 1e-20: best = tt; break
        if best is not None: break
    mp.mp.dps = dps
    return newton(mp.mpc(best), 300)

def lambda_data():
    out = {}
    for zs, *_ in SER:
        z = F(zs); pol = pari(f'{z.denominator}*t*(1-t)*(1-9*t)-({z.numerator})*(1-9*t^2)^2'); out[zs] = []
        for Fp in pari.factor(pol)[0]:
            deg = int(pari.poldegree(Fp)); co = [int(pari.polcoef(Fp, k)) for k in range(deg, -1, -1)]
            r = sorted(mp.polyroots(co, maxsteps=800, extraprec=1000), key=abs)[0]
            tau = robust_solve(r); r = bl.tfun(tau); lt = bl.lam_at(tau); D = bl.disc_of(tau)
            vec = [lt] + [r ** k for k in range(deg)]
            sv = '[' + ','.join(f'({mp.nstr(mp.re(v), 310)})+I*({mp.nstr(mp.im(v), 310)})' for v in vec) + ']'
            dep = [int(x) for x in pari(f'lindep({sv})')]
            R = [F(-dep[k + 1], dep[0]) for k in range(deg)]
            err = abs(sum(mp.mpf(c.numerator) / c.denominator * r ** k for k, c in enumerate(R)) - lt)
            assert err < mp.mpf(10) ** -290, err
            out[zs].append({'F': str(Fp), 'D': D, 'lam': [str(c) for c in R]})
    return out

# ---------- the PF operator on the annulus ----------
Xs, ts = sp.symbols('X t')
p2 = ts * (1 - ts) * (1 - 9 * ts); p1 = 1 - 20 * ts + 27 * ts ** 2; p0 = 9 * ts - 3
SETUP = {2: (1 + Xs, (1, 2), 3, 3), 3: (1 / Xs, (1, 3), 4, 2)}   # t(X), exponents*e, e, width of annulus

def transformed(phi):
    d1 = sp.diff(phi, Xs); d2 = sp.diff(phi, Xs, 2)
    P2, P1, P0 = (q.subs(ts, phi) for q in (p2, p1, p0))
    q2 = P2 / d1 ** 2; q1 = -P2 * d2 / d1 ** 3 + P1 / d1; q0 = P0
    den = sp.lcm([sp.fraction(sp.together(q))[1] for q in (q2, q1, q0)])
    qs = [sp.Poly(sp.cancel(q * den), Xs) for q in (q2, q1, q0)]
    g = sp.gcd(sp.gcd(qs[0], qs[1]), qs[2]); qs = [sp.Poly(sp.quo(q, g), Xs) for q in qs]
    return [[F(int(c.p), int(c.q)) for c in reversed(q.all_coeffs())] for q in qs]

def coeff_eq(qs, a, M):
    q2, q1, q0 = qs; eq = {}
    for j, c in enumerate(q2): n = M - j + 2; e = n + a; eq[n] = eq.get(n, 0) + c * e * (e - 1)
    for j, c in enumerate(q1): n = M - j + 1; e = n + a; eq[n] = eq.get(n, 0) + c * e
    for j, c in enumerate(q0): n = M - j; eq[n] = eq.get(n, 0) + c
    return {k: v for k, v in eq.items() if v != 0}

def two_sided(qs, a, N, seeds):
    c = dict(seeds); lo, hi = min(c), max(c)
    for M in range(lo - 5, lo + N):
        eq = coeff_eq(qs, a, M)
        if not eq: continue
        top = max(eq)
        if top <= hi or any(k not in c for k in eq if k != top): continue
        c[top] = -sum(v * c[k] for k, v in eq.items() if k != top) / eq[top]; hi = top
        if hi >= N: break
    for M in range(hi, -N - 10, -1):
        eq = coeff_eq(qs, a, M)
        if not eq: continue
        bot = min(eq)
        if bot >= lo or bot in c or any(k not in c for k in eq if k != bot): continue
        c[bot] = -sum(v * c[k] for k, v in eq.items() if k != bot) / eq[bot]; lo = bot
        if lo <= -N: break
    return c

def v(x, p):
    if x == 0: return 10 ** 9
    n, d = x.numerator, x.denominator; k = 0
    while n % p == 0: n //= p; k += 1
    while d % p == 0: d //= p; k -= 1
    return k

def laurent(l, N):
    phi, ks, e, _ = SETUP[l]; qs = transformed(phi); out = []
    for k in ks:
        a = F(k, e); A = two_sided(qs, a, N, {0: F(1), 1: F(0)}); B = two_sided(qs, a, N, {0: F(0), 1: F(1)})
        n0 = max(n for n in A if n in B and n <= N - 2); x = -A[n0] / B[n0]
        c = {n: A[n] + x * B[n] for n in A if n in B and abs(n) <= N - 4}
        out.append((a, c))
    return out

def padic(q, l):
    if q == 0: return pari(0)
    return pari(f'({q.numerator}+O({l}^{v(q, l) + v(q.denominator, l) + PREC + 60}))/{q.denominator}')

def Xof(l, tP): return tP - 1 if l == 2 else 1 / tP
def dtdX(l, XP): return 1 if l == 2 else -1 / XP ** 2

def Nmat(l, sols, XP, lam):
    rows = []
    for a, c in sols:
        L = 0; Ld = 0
        for n, cn in c.items():
            cc = padic(cn, l); L += cc * XP ** n; Ld += cc * n * XP ** (n - 1)
        psid = (pari(f'{a.numerator}/{a.denominator}') * L / XP + Ld) / dtdX(l, XP)
        rows += [L, psid - lam * L]
    return pari.matrix(2, 2, rows)

S = pari('[1,0;0,-1]')
def trpoly(l, Nu, Nt, c):
    """J_P = M_P S M_P^{-1}, M_P = diag(r^k1, r^k2) N_P with r = X^(1/e); tr(J_u J_tau) over all branches r."""
    Xu = Nu * S * Nu ** -1; Y = Nt * S * Nt ** -1
    a = Xu[0, 0] * Y[0, 0] + Xu[1, 1] * Y[1, 1]; b = Xu[0, 1] * Y[1, 0]; d = Xu[1, 0] * Y[0, 1]
    y = pari('y_')
    if l == 2: return (y - a) ** 3 - 3 * b * d * (y - a) - (b ** 3 * c + d ** 3 / c)
    return (y - a) ** 2 - (b ** 2 * c + d ** 2 / c + 2 * b * d)

def s_squared(l, P, hm, k, DuDt):
    """the value of s^2 = D_u D_tau tr^2, common to all branches and all conjugates over Q_l (asserted)."""
    dg = (3 if l == 2 else 2) * k
    Q = pari(f'my(al={P},hm={hm},k={k},dg={dg},pts=vector(dg+1,j,j-1-dg\\2),vals); '
             f'vals=vector(dg+1,j,my(e=lift(subst(al,y_,pts[j]))); matdet(matrix(k,k,r,c,polcoef(lift(Mod(e*y^(c-1),hm)),r-1,y)))); '
             f'polinterpolate(pts,vals,y_)')
    Rr = Q * pari.subst(Q, 'y_', -pari('y_')); m = int(pari.poldegree(Rr, 'y_')) // 2
    ev = [pari.polcoef(Rr, 2 * j, 'y_') * pari(DuDt) ** (m - j) for j in range(m + 1)]
    ev = [c / ev[-1] for c in ev]
    Sg = -ev[-2] / m                                  # (w - S)^m: read S off the subleading coefficient
    Sq = F(str(pari.bestappr(Sg)))
    # every coefficient must agree with (w - S)^m to the working precision
    dif = [ev[j] - pari(sp.binomial(m, j)) * pari(str(-Sq)) ** (m - j) for j in range(m)]
    worst = min(10 ** 6 if dj == 0 else int(pari.valuation(dj, l)) for dj in dif)
    assert Sq.denominator == 1 and worst > 20, (Sq, worst)
    return int(Sq), worst

SIGMA = {'u0': -1, 'u1': 1}       # s ~ 12 sigma_u x near the pole u (s/x -> -12 at t=-1/3, +12 at t=+1/3)

def s_of_t(r):
    """the rational function s of lem:ALfrob, s^2 = P(x)"""
    return ((9 * r ** 2 - 18 * r + 1) * (9 * r ** 2 - 2 * r + 1)) / (1 - 9 * r ** 2) ** 2

def as_rational(el, hm, l):
    """an element of Q_l[y]/hm that is a rational number: return it, and the valuation of its other coordinates"""
    L = pari.lift(el); k = int(pari.poldegree(hm))
    hi = min([10 ** 6] + [int(pari.valuation(pari.polcoef(L, j, 'y'), l)) for j in range(1, k) if pari.polcoef(L, j, 'y') != 0])
    return F(str(pari.bestappr(pari.polcoef(L, 0, 'y')))), hi

def sqrt1(c, n):
    """the square root of c == 1 that is == 1, by the binomial series"""
    x = c - 1; out = 1; term = 1
    for j in range(1, n):
        term = term * x * (F(1, 2) - j + 1) / j; out = out + term
    return out

def green(l, p, q):
    w = SETUP[l][3]; return min(p, q) * (w - max(p, q)) / w

def main():
    lam = json.load(open(sys.argv[1])) if len(sys.argv) > 1 else lambda_data()
    res = {'lambda': lam, 'pole_pairing': {}, 'laurent_decay': {}, 'series': []}
    for l in [2, 3]:
        sols = laurent(l, int(PREC * 1.6) + 20)
        res['laurent_decay'][l] = {str(a): {'forward_min_val': min(v(c[n], l) for n in c if n > 0),
                                            'backward_val_at_-40': v(c[-40], l)} for a, c in sols}
        Np = {}
        for nm, (tu, lu, Du) in POLES.items():
            XP = Xof(l, padic(tu, l)); Np[nm] = (Nmat(l, sols, XP, padic(lu, l)), XP, Du)
        P = trpoly(l, Np['u0'][0], Np['u1'][0], Np['u1'][1] / Np['u0'][1])
        co = [pari.polcoef(P, j, 'y_') for j in range(int(pari.poldegree(P, 'y_')) + 1)]
        res['pole_pairing'][l] = [str(pari.bestappr(pari.round(c * 1, 1) if False else c)) for c in co]
        for zs, B, w2, w3 in SER:
            z = F(zs); Pz = 1 - 40 * z + 144 * z * z; target = w2 if l == 2 else w3
            pred_by_factor = []
            for fac in lam[zs]:
                Fp = pari(fac['F']); D = fac['D']; R = [pari(x) for x in fac['lam']]
                for h in pari.factorpadic(Fp, l, PREC + 40)[0]:
                    k = int(pari.poldegree(h)); hm = pari(f'subst(({h})/pollead({h}),t,y)')
                    root = pari(f'Mod(y,{hm})'); XP = Xof(l, root)
                    pos = F(int(pari.valuation(pari.norm(XP), l)), k)
                    rec = {'z': zs, 'l': l, 'factor': fac['F'], 'D_tau': D, 'deg': k, 'ord_X': str(pos),
                           'in_annulus': 0 < pos < SETUP[l][3], 'pairs': {}}
                    total = 0; signed = 0
                    if rec['in_annulus']:
                        lamt = sum(c * root ** i for i, c in enumerate(R)); Nt = Nmat(l, sols, XP, lamt)
                        for nm, (Nu, Xu, Du) in Np.items():
                            pu = F(v(F(POLES[nm][0]) - 1, l)) if l == 2 else F(-v(POLES[nm][0], l))
                            dist = F(int(pari.valuation(pari.norm(XP - Xu), l)), k)
                            s2, acc = s_squared(l, trpoly(l, Nu, Nt, XP / Xu), hm, k, Du * D)
                            # branch structure: at l=2 the products b,d of trpoly vanish (tr is the same on all three
                            # branches); at l=3 the diagonal part a vanishes (the two branches give tr and -tr)
                            Ju = Nu * S * Nu ** -1; Jt = Nt * S * Nt ** -1
                            aa = Ju[0, 0] * Jt[0, 0] + Ju[1, 1] * Jt[1, 1]; bb = Ju[0, 1] * Jt[1, 0]; dd = Ju[1, 0] * Jt[0, 1]
                            vv = lambda g: 10 ** 6 if g == 0 else int(pari.valuation(pari.norm(g), l)) // k
                            shape = min(vv(bb), vv(dd)) if l == 2 else vv(aa)
                            assert shape > 60, shape
                            n = 4 * abs(Du * D) - s2
                            quat = None if n == 0 else int(pari.hilbert(-3, -n, l))
                            tr2 = F(s2, Du * D)
                            Xval = 6 * B * abs(z) * mp.sqrt(mp.mpf(tr2.numerator) / tr2.denominator) / mp.sqrt(mp.mpf(Pz.numerator) / Pz.denominator)
                            Xr = F(str(pari.bestappr(pari(mp.nstr(Xval, 40)))))
                            assert abs(Xval - mp.mpf(Xr.numerator) / Xr.denominator) < mp.mpf(10) ** -30
                            wgt = green(l, pos, pu) if l == 2 else max(F(0), dist - pu)
                            total += wgt * Xr
                            # signed formula of prop:Bl23: at 2 the trace is branch-independent (= aa); at 3 take the
                            # branch rho == 1 of (X_tau/X_u)^(1/4), i.e. sigma = rho^2 = sqrt(X_tau/X_u) == 1
                            if wgt != 0:
                                trb = aa if l == 2 else bb * sqrt1(XP / Xu, 4 * PREC) + dd / sqrt1(XP / Xu, 4 * PREC)
                                signed = signed + SIGMA[nm] * pari(f'{wgt.numerator}/{wgt.denominator}') * trb
                            rec['pairs'][nm] = {'pos_u': str(pu), 'ord(X_tau-X_u)': str(dist), '|s|': int(sp.sqrt(s2)),
                                                'n': n, 'hilbert(-3,-n)_l': quat, 'X_u=6B|z||tr|/sqrt(P)': str(Xr),
                                                'weight': str(wgt), 'digits': acc, 'J_shape_digits': min(shape, 999)}
                    if signed == 0: cl, hi = F(0), 10 ** 6
                    else: cl, hi = as_rational(-6 * B * pari(f'{z.numerator}/{z.denominator}') * signed / s_of_t(root), hm, l)
                    assert hi > 60, hi
                    rec['predicted_|c_l|'] = str(total); rec['|ord_l W_z|'] = str(abs(target))
                    rec['signed_c_l'] = str(cl); rec['ord_l W_z'] = str(target)
                    rec['match'] = (total == abs(target)) and (cl == target); pred_by_factor.append(rec['match'])
                    res['series'].append(rec)
                    print(zs, l, D, rec['ord_X'], {u: (p['|s|'], p['weight'], p['X_u=6B|z||tr|/sqrt(P)']) for u, p in rec['pairs'].items()},
                          'pred', rec['predicted_|c_l|'], 'signed c_l', rec['signed_c_l'], 'target', target, rec['match'], flush=True)
    res['signed_5_11'] = check_5_11(lam)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'b_local_2_3.json'), 'w') as fh: json.dump(res, fh, indent=1, default=str)
    print('all match:', all(r['match'] for r in res['series']) and all(r['match'] for r in res['signed_5_11']))

def check_5_11(lam, N=260, prec=36):
    """the signed formula with w = m_l at l = 5, 11 (disc of u0): reproduces prop:Bl511 without the congruence"""
    sols = bl.local_solutions(N); out = []
    for z, B, l, target in bl.CASES:
        for fac in lam[str(z)]:
            R = [pari(x) for x in fac['lam']]
            for h in pari.factorpadic(pari(fac['F']), l, prec)[0]:
                k = int(pari.poldegree(h)); hm = pari(f'subst(({h})/pollead({h}),t,y)'); root = pari(f'Mod(y,{hm})')
                vv = int(pari.valuation(pari.norm(root + pari('1/3')), l))
                if vv < k: continue
                m = F(vv, k); s = root + pari('1/3'); A = B_ = Ad = Bd = pari(0); sp_ = pari(1)
                for n in range(N - 1):
                    A += pari(str(sols[0][n])) * sp_; B_ += pari(str(sols[1][n])) * sp_
                    Ad += pari(str(sols[0][n + 1] * (n + 1))) * sp_; Bd += pari(str(sols[1][n + 1] * (n + 1))) * sp_
                    sp_ *= s
                lt = sum(c * root ** i for i, c in enumerate(R)); Mu = pari('[1,-3/2;0,1]')
                Mt = pari.matrix(2, 2, [A, Ad - lt * A, B_, Bd - lt * B_])
                tr = pari.trace(Mu * S * Mu ** -1 * Mt * S * Mt ** -1)
                cl, hi = as_rational(-6 * B * pari(f'{z.numerator}/{z.denominator}') * SIGMA['u0'] * pari(f'{m.numerator}/{m.denominator}') * tr / s_of_t(root), hm, l)
                assert hi > 25, hi
                out.append({'z': str(z), 'l': l, 'D_tau': fac['D'], 'signed_c_l': str(cl), 'ord_l W_z': str(target), 'match': cl == target})
                print(z, l, fac['D'], 'signed c_l', cl, 'target', target, cl == target, flush=True)
    return out

if __name__ == '__main__':
    main()
