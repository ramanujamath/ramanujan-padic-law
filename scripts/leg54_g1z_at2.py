"""Step (B) of (G1_z) for Leg54 at l = 2, on the Gamma_0(9) cover (round 27).

At l = 2 the pole t_u = 1/2 of x on the cubic line X_0(3) reduces to t = infinity, the elliptic point of order 3 of
Gamma_0(3) (j = 0 is supersingular at 2), so the residue-disc formula cannot be used on the t-line: the Picard--Fuchs
equation is singular at t = infinity, inside the disc.  We pass to X_0(9), which has no elliptic points:
    v = 3 eta(9tau)^3/eta(tau)^3,  y = v/(1+v) = c(q^3)/a(q^3),  1 - t = ((1-y)/(1+2y))^3   (Borwein),
and use the coordinate eta = 1/y.  The cover y -> t has degree 3 and is totally ramified over t = infinity (y = -1/2, i.e.
eta = -2) and t = 1 (y = 1).  The cusps of X_0(9) are y = 0, 1, zeta, zeta^2, distinct mod 2, and the preimage of the
elliptic point is y = infinity, an ordinary point; so y is a coordinate on the smooth model over Z_2, and the three poles
of x on X_0(9),
    eta^3 - 12 eta^2 - 6 eta - 10 = 0      (t(eta) = 1/2; Eisenstein at 2, so ord_2 eta_u = 1/3),
lie in the residue disc |eta|_2 < 1 of y = infinity, which contains no cusp.  The weight-one form c(q^3) = y a(q^3) does
not vanish on the upper half plane, and its Picard--Fuchs equation in eta is
    (eta^3 - 1) f'' + 3 eta^2 f' + eta f = 0,
regular on the disc (checked on q-expansions).  All six points of Z_z = x^{-1}(z) on X_0(9) lie in the same disc when
2 | den(z).  This is the shared-disc case of Proposition prop:Blocfam (L5 and L9 at 2): each pole contributes with
weight ord_2(eta_tau - eta_u), so
    c_2 = (lam B z / (2 (1 - lam z))) sum_u ord_2(eta_tau - eta_u) tr(J_u J_tau),       lam = 108,
the same prefactor as on the t-line (r_u = lim s/x = -lam at each pole, s(tau) = 1 - lam z).
lambda_P is computed from tau in the frame (omega, nabla_{d/deta} omega), omega with periods (f0, tau f0), f0 = c(q^3):
    lambda = (theta_q log f0)/(theta_q eta) + 1/(2 pi i theta_q eta * 2 i Im tau),
and recognised in Q(eta_P).

Usage: python3 scripts/leg54_g1z_at2.py   -> data/anomalous/outside/leg54_g1z_at2.json
"""
import os, json
from fractions import Fraction as Fr
import mpmath as mp
import cypari2

pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9); pari.set_real_precision(340)
mp.mp.dps = 320
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
LAM = 108
SER = {56: (Fr(-1, 108), 1, 3), 57: (Fr(1, 300), 1, 32), 58: (Fr(-1, 1350), 13, 81), 59: (Fr(1, 1836), 11, 96),
       60: (Fr(-1, 3267), 2, 15), 61: (Fr(1, 8748), 17, 160), 62: (Fr(1, 110700), 527, 6144),
       63: (Fr(1, 326700), 1427, 18144), 64: (Fr(1, 27000108), 87659, 1500000)}
POLE = 'e^3-12*e^2-6*e-10'


def qdata(tau):
    """eta = 1/y, theta log eta, theta log f0 at tau."""
    q = mp.exp(2j * mp.pi * tau)
    lv = mp.log(3) + 2j * mp.pi * tau; Lv = mp.mpf(1); lf = mp.log(3) + 2j * mp.pi * tau; Lf = mp.mpf(1)
    qn = q; n = 1; eps = mp.mpf(10) ** (-mp.mp.dps - 10)
    while abs(qn) > eps:
        cv = (-3) + (3 if n % 9 == 0 else 0)          # v = 3 q prod (1-q^n)^-3 (1-q^{9n})^3
        cf = (-1 if n % 3 == 0 else 0) + (3 if n % 9 == 0 else 0)
        lv += cv * mp.log(1 - qn); Lv -= cv * n * qn / (1 - qn)
        if cf: lf += cf * mp.log(1 - qn); Lf -= cf * n * qn / (1 - qn)
        qn *= q; n += 1
    v = mp.exp(lv)
    e = 1 + 1 / v                       # eta = 1/y = (1+v)/v
    the = -Lv / v                      # theta eta = -(theta v)/v^2 = -Lv/v
    return e, the / e, Lf


def efun(tau): return qdata(tau)[0]


def lam_at(tau):
    e, Le, Lf = qdata(tau); the = e * Le
    return Lf / the + 1 / (2j * mp.pi * the * 2j * mp.im(tau))


def solve_tau(r):
    def newton(tau, its, tol):
        for _ in range(its):
            if mp.im(tau) < 0.005: return None
            e, Le, _ = qdata(tau)
            st = (e - r) / (2j * mp.pi * e * Le)
            if abs(st) > 0.03: st = st * 0.03 / abs(st)
            tau -= st
            if abs(st) < tol: return tau
        return None
    dps = mp.mp.dps; mp.mp.dps = 40; best = None
    for y0 in (0.6, 0.45, 0.35, 0.28, 0.22, 0.17, 0.13, 0.1, 0.07, 0.05, 0.035, 0.025):
        for x0 in range(-18, 19):
            tt = newton(mp.mpc(x0 / 36, y0), 300, mp.mpf(10) ** -30)
            if tt is not None and abs(efun(tt) - r) < 1e-25: best = tt; break
        if best is not None: break
    mp.mp.dps = dps
    assert best is not None, r
    return newton(mp.mpc(best), 500, mp.mpf(10) ** (-mp.mp.dps + 20))


def recog(val, basis, tol_digits=270):
    vec = [val] + basis
    sv = '[' + ','.join(f'({mp.nstr(mp.re(v), 315)})+I*({mp.nstr(mp.im(v), 315)})' for v in vec) + ']'
    dep = [int(x) for x in pari(f'lindep({sv})')]
    R = [Fr(-dep[k + 1], dep[0]) for k in range(len(basis))]
    err = abs(sum(mp.mpf(x.numerator) / x.denominator * bv for x, bv in zip(R, basis)) - val)
    assert err < mp.mpf(10) ** -tol_digits, err
    return R


def disc_of(tau):
    tr_, ti_ = mp.nstr(mp.re(tau), 310), mp.nstr(mp.im(tau), 310)
    a, b, c = [int(x) for x in pari(f'lindep([({tr_}+I*({ti_}))^2,({tr_}+I*({ti_})),1])')]
    return b * b - 4 * a * c


def check_pf(M=90):
    pari(f'M={M}; et(k)=prod(n=1,M\\k+2,1-q^(k*n)+O(q^M));')
    pari('v=3*q*et(9)^3/et(1)^3; y=v/(1+v); f0=3*q*et(9)^3/et(3); yr=serreverse(y); f=subst(f0,q,yr);')
    r1 = pari('q^2*(1-q^3)*deriv(deriv(f,q),q)-q*(1+2*q^3)*deriv(f,q)+f')   # y-form of the eta-equation
    pari('u=27*q*et(3)^12/et(1)^12; t=u/(1+u);')
    r2 = pari('t-(1-((1-y)/(1+2*y))^3)')
    return bool(pari(f'valuation({r1},q)') >= M - 5) and bool(pari(f'valuation({r2},q)') >= M - 5)


def local_solutions(N):
    """phi_A = 1 + O(s^2), phi_B = s + O(s^2) at eta = e0 + s, e0 a root of POLE; coefficients in Q[e0]."""
    Pc = pari(POLE)
    e0 = pari(f'Mod(e,{Pc})')
    P2 = [e0 ** 3 - 1, 3 * e0 ** 2, 3 * e0, pari(1)]
    P1 = [3 * e0 ** 2, 6 * e0, pari(3)]
    P0 = [e0, pari(1)]
    inv0 = 1 / P2[0]; sols = []
    for init in ((pari(1), pari(0)), (pari(0), pari(1))):
        a = [init[0] * pari(f'Mod(1,{Pc})'), init[1] * pari(f'Mod(1,{Pc})')]
        for n in range(N - 2):
            tot = pari(0)
            for j in range(1, 4):
                k = n - j + 2
                if k >= 0: tot += P2[j] * (k * (k - 1)) * a[k]
            for j in range(3):
                k = n - j + 1
                if k >= 0: tot += P1[j] * k * a[k]
            for j in range(2):
                k = n - j
                if k >= 0: tot += P0[j] * a[k]
            a.append(-tot * inv0 / ((n + 2) * (n + 1)))
        sols.append([pari.lift(x) for x in a])
    return sols


def main(prec=int(os.environ.get('LEG_PREC', 160)), N=int(os.environ.get('LEG_N', 500))):
    out = {'pf_checked': check_pf()}
    print('PF and Borwein relation checked:', out['pf_checked'], flush=True)
    Pc = pari(POLE)
    # lambda at the poles, as a polynomial in eta_u
    er = [r for r in mp.polyroots([1, -12, -6, -10], maxsteps=500, extraprec=800) if abs(mp.im(r)) < 1e-100][0]
    er = mp.re(er)
    tauu = solve_tau(er); lu = recog(lam_at(tauu), [er ** k for k in range(3)])
    out['pole'] = {'eta_u': mp.nstr(er, 20), 'tau_u': mp.nstr(tauu, 20), 'D_u': disc_of(tauu), 'lambda_u': [str(x) for x in lu]}
    print('pole', out['pole'], flush=True)
    sols = local_solutions(N)
    # splitting field of the pole cubic, and the three poles in it
    G = pari.polredbest(pari.nfsplitting(Pc)); G = pari.subst(G, pari.variable(G), 'g')
    roots = [pari.lift(r) for r in pari.nfroots(G, pari.subst(Pc, 'e', 'x'))]   # in Q[g]
    assert len(roots) == 3
    out['series'] = []
    for i, (z, A, B) in SER.items():
        num, den = z.numerator, z.denominator
        if den % 2: continue
        pref = Fr(LAM) * B * z / (2 * (1 - LAM * z))
        pol = pari(f'{den}*((e+2)^3-(e-1)^3)*(e-1)^3+27*({num})*(2*(e-1)^3-(e+2)^3)^2')
        srec = {'i': i, 'z': str(z), 'A': A, 'B': B, 'factors': []}
        for Fp in pari.factor(pol)[0]:
            Fp = pari.subst(Fp, 'e', 'x'); deg = int(pari.poldegree(Fp))
            co = [float(0)] * 0
            cr = [mp.mpf(int(pari.polcoef(Fp, k))) for k in range(deg, -1, -1)]
            rts = mp.polyroots(cr, maxsteps=1500, extraprec=1500)
            r = sorted(rts, key=lambda v: -abs(mp.im(v)))[0]
            tau = solve_tau(r); r = efun(tau); lt = lam_at(tau); Dt = disc_of(tau)
            Rl = recog(lt, [r ** k for k in range(deg)])
            frec = {'factor': str(Fp), 'D_tau': Dt, 'lambda_tau': [str(x) for x in Rl], 'places': []}
            cp = pari.polcompositum(Fp, pari.subst(G, 'g', 'x'), 1)[0]
            Rc, at, bt = cp[0], cp[1], cp[2]
            pr = pari.polredbest(Rc, 1); Rn = pr[0]; ch = pari.lift(pr[1])
            at = pari(f'Mod(subst(lift({at}),x,{ch}),{Rn})'); bt = pari(f'Mod(subst(lift({bt}),x,{ch}),{Rn})')
            for h in pari.factorpadic(Rn, 2, prec)[0]:
                k = int(pari.poldegree(h)); h = pari(h) / pari.pollead(h)
                hy = pari(f'subst({h},x,w)'); W = pari(f'Mod(w,{hy})')
                T = pari.subst(pari.lift(at), 'x', W); gg = pari.subst(pari.lift(bt), 'x', W)
                lam_t = sum(pari(f'{x.numerator}/{x.denominator}') * T ** kk for kk, x in enumerate(Rl))
                tot = pari(0); ws = []
                for rt in roots:
                    eu = pari.subst(rt, 'g', gg)
                    sv = T - eu; wv = Fr(int(pari(f'valuation(norm({sv}),2)')), k)
                    ws.append(str(wv))
                    if wv <= 0: continue
                    Aa = Bb = Ad = Bd = pari(0); sp_ = pari(1)
                    for n in range(N - 1):
                        c0 = pari.subst(sols[0][n], 'e', eu); c1 = pari.subst(sols[1][n], 'e', eu)
                        d0 = pari.subst(sols[0][n + 1], 'e', eu) * (n + 1); d1 = pari.subst(sols[1][n + 1], 'e', eu) * (n + 1)
                        Aa += c0 * sp_; Bb += c1 * sp_; Ad += d0 * sp_; Bd += d1 * sp_
                        sp_ *= sv
                    lam_u = sum(pari(f'{x.numerator}/{x.denominator}') * eu ** kk for kk, x in enumerate(lu))
                    Mu = pari.matrix(2, 2, [1, -lam_u, 0, 1]); Dg = pari('[1,0;0,-1]')
                    Mt = pari.matrix(2, 2, [Aa, Ad - lam_t * Aa, Bb, Bd - lam_t * Bb])
                    det = Aa * Bd - Ad * Bb
                    try:
                        tr = pari.trace(Mu * Dg * Mu ** -1 * Mt * Dg * Mt ** -1)
                    except Exception as ex:
                        print('  singular transport, det =', pari.lift(det), 'sv =', pari.lift(sv), flush=True); tot = None; break
                    tot += pari(str(wv)) * tr
                if tot is None:
                    frec['places'].append({'deg_h': k, 'weights': ws, 'c_2': 'not computed'}); continue
                cl = pari.lift(pari(f'{pref.numerator}/{pref.denominator}') * tot)
                hi = [pari.polcoef(cl, j, 'w') for j in range(1, k)]
                const = pari.polcoef(cl, 0, 'w') + pari(f'O(2^{prec // 2})')
                okc = all(x == 0 or int(pari.valuation(x, 2)) > prec // 3 for x in hi)
                sq = pari.bestappr(const ** 2)
                ent = {'deg_h': k, 'weights': ws, 'constant': bool(okc), 'c_2^2': str(sq)}
                if str(pari.type(sq)) in ('t_INT', 't_FRAC') and int(pari.issquare(sq)): ent['c_2'] = str(pari.bestappr(const))
                frec['places'].append(ent)
                print(i, z, 'D_tau', Dt, ent, flush=True)
            srec['factors'].append(frec)
        out['series'].append(srec)
    with open(os.path.join(ROOT, 'data', 'anomalous', 'outside', 'leg54_g1z_at2.json'), 'w') as fh:
        json.dump(out, fh, indent=1)


if __name__ == '__main__':
    main()
