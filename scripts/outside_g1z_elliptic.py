"""Local terms of (G1_z) for the two outside series whose prime l | den(z) is prime to the level:
Franel^4 z = 1/1296 at l = 3 (X_0(10)) and Cooper 7 z = 1/125 at l = 5 (X_0(7)).

The poles of x are elliptic points of order e (e = 2 for Franel^4, e = 3 for Cooper 7).  On the fine curve
(X_1(10), X_1(7)) the coordinate at the pole u is w with t - t_u = w^e, and the transport of J_tau to u is done there.
We work on the t-line with the period f0, f0^2 = theta_q t / t, which satisfies

    P2 f'' + P1 f' + P0 f = 0,   P1 = P2 / t                                                       (PF)

(P2, P0 below; recognised from q-expansions and checked to O(q^N)).  At t_u the exponents of (PF) are
rho_1 = (e-1)/(2e), rho_2 = (e+1)/(2e); with s = t - t_u the local solutions are s^rho_1 A(s), s^rho_2 B(s),
A(0) = B(0) = 1, computed exactly in Q(t_u).  In the fine frame omega~ = w^{-(e-1)/2} omega, (w^{-(e-1)/2} f0 is
holomorphic and nonzero at w = 0) the horizontal functionals are A(w^e), w B(w^e), the stabilizer of u acts on w by
a primitive e-th root of unity and on omega~(0), nabla_w omega~(0) by distinct characters, so these are the two CM
eigenlines at u and lambda~_u = 0, i.e. J_u = diag(1,-1) in that frame.  With lambda~ = e w^{e-1} lambda - (e-1)/(2w)
for the second eigenline at tau (lambda = lambda_tau in the frame (omega, nabla_{d/dt} omega)), a short computation
gives, with no root of s,

    tr(J_u J_tau) = 2e [AB + s(AB)' - 2 s lambda AB] / [AB + e s (A B' - A' B)]   at s = t_tau - t_u.    (T)

(T) -> 2 as tau -> u.  Then  c^(*) = -(B z / (2 s(tau))) r_u w_l tr(J_u J_tau),  r_u = lim s/x,  w_l = ord_l(t_tau - t_u)
in the coordinate t, is the expression of Proposition prop:Blocfam read on the coarse curve.  The script prints
c^(*) (times sqrt(m) where the twist field is imaginary quadratic) next to the fitted value (1/2)(v_l - v_lbar)(W_z).

The correct local term (prop:Bellout) is

    c = -kappa (m^2 / r_u) (w_l / e) tr(J_u J_tau),   kappa = lambda B z / s(tau),

with m the order of the pole of x in tau (4 for Franel^4, 3 for Cooper 7; outside_elliptic_residue.py), w_l/e the
valuation of the fine coordinate w, and lambda = -6, -3 the constant of obs:G3out (lambda C_p = eta_p X_p).  For a
C-family (kappa = 2cBz/s, m = 2, e = 1, r_u^2 = 16c) this is prop:Blocfam.  Since r_u^2 = c_fam, c = c^(*) 2 lambda m^2/(r_u^2 e).

Usage: python3 scripts/outside_g1z_elliptic.py   -> data/anomalous/outside/chain/elliptic_local.json
"""
import os, json
from fractions import Fraction as Fr
import mpmath as mp
import cypari2

pari = cypari2.Pari(); pari.allocatemem(2 * 10 ** 9); pari.set_real_precision(340)
mp.mp.dps = 320
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')

FAM = {
    'franel4': dict(eta={2: 1, 10: 3, 1: -3, 5: -1}, mob=(1, 0, 4, 1),       # t = h/(1+4h)
                    P2='t*(1+t)^2*(4*t-1)^2*(4*t^2+1)^2', P0='1/2+7/4*t+20*t^2+35*t^3-80*t^4+28*t^5-32*t^6',
                    xnum='t*(1-3*t-4*t^2)', xden='(1+4*t^2)^2', snum='(1+2*t-4*t^2)*(1-8*t-4*t^2)', poles='4*t^2+1', e=2, lam=-6, m=4),
    'cooper7': dict(eta={7: 4, 1: -4}, mob=(1, 0, 0, 1),
                    P2='t*(1+13*t+49*t^2)^2', P0='-2-32*t-98*t^2',
                    xnum='t', xden='(1+13*t+49*t^2)', snum='(1-49*t^2)', poles='49*t^2+13*t+1', e=3, lam=-3, m=3),
}
SER = [('franel4', Fr(1, 1296), 65, 3, -2, (1, 1, 1), 1, Fr(3)),     # fam, z, B, l, m, alpha=(u,v,w) of norm l^e', e', coef
       ('cooper7', Fr(1, 125), 21, 5, -1, (2, 1, 1), 1, Fr(3))]


def cn(eta, n): return sum(e for d, e in eta.items() if n % d == 0)


def tdata(fam, tau):
    """t, theta t, theta^2 t at tau (theta = q d/dq)."""
    f = FAM[fam]; q = mp.exp(2j * mp.pi * tau)
    lh = 2j * mp.pi * tau; L1 = mp.mpf(1); L2 = mp.mpf(0); qn = q; n = 1; eps = mp.mpf(10) ** (-mp.mp.dps - 10)
    while abs(qn) > eps:
        c = cn(f['eta'], n)
        if c: lh += c * mp.log(1 - qn); L1 -= c * n * qn / (1 - qn); L2 -= c * n * n * qn / (1 - qn) ** 2
        qn *= q; n += 1
    h = mp.exp(lh); th = h * L1; tth = h * (L1 * L1 + L2)
    a, b, c, d = f['mob']; den = c * h + d                       # t = (a h + b)/(c h + d), ad - bc = 1
    t = (a * h + b) / den; tt = th / den ** 2; ttt = tth / den ** 2 - 2 * c * th * th / den ** 3
    return t, tt, ttt


def lam_at(fam, tau):
    t, tt, ttt = tdata(fam, tau)
    return (ttt / tt ** 2 - 1 / t) / 2 + 1 / (2j * mp.pi * tt * 2j * mp.im(tau))


def solve_tau(fam, r):
    def newton(tau, its, tol):
        for _ in range(its):
            if mp.im(tau) < 0.01: return None
            t, tt, _ = tdata(fam, tau)
            st = (t - r) / (2j * mp.pi * tt)
            if abs(st) > 0.05: st = st * 0.05 / abs(st)
            tau -= st
            if abs(st) < tol: return tau
        return None
    dps = mp.mp.dps; mp.mp.dps = 40; best = None
    starts = [mp.mpc(x / 40, y) for y in (0.6, 0.4, 0.3, 0.2, 0.15, 0.1, 0.07, 0.05) for x in range(-20, 21)]
    for s0 in starts:
        tt = newton(mp.mpc(s0), 200, mp.mpf(10) ** -30)
        if tt is not None and abs(tdata(fam, tt)[0] - r) < 1e-25: best = tt; break
    mp.mp.dps = dps
    assert best is not None, (fam, r)
    return newton(mp.mpc(best), 400, mp.mpf(10) ** (-mp.mp.dps + 20))


def recog(val, basis, tol_digits=280):
    vec = [val] + basis
    sv = '[' + ','.join(f'({mp.nstr(mp.re(v), 315)})+I*({mp.nstr(mp.im(v), 315)})' for v in vec) + ']'
    dep = [int(x) for x in pari(f'lindep({sv})')]
    R = [Fr(-dep[k + 1], dep[0]) for k in range(len(basis))]
    err = abs(sum(mp.mpf(x.numerator) / x.denominator * bv for x, bv in zip(R, basis)) - val)
    assert err < mp.mpf(10) ** -tol_digits, err
    return R


def disc_of(tau):
    a, b, c = [int(x) for x in pari(f'lindep([({mp.nstr(tau**2, 310)}),({mp.nstr(tau, 310)}),1])'.replace('j', '*I'))]
    return b * b - 4 * a * c


def check_pf(fam, M=150):
    f = FAM[fam]
    prod = '*'.join(f'(1-q^{n}+O(q^{M}))^({cn(f["eta"], n)})' for n in range(1, M) if cn(f['eta'], n))
    a, b, c, d = f['mob']
    pari(f'Hq=q*{prod}'); pari(f'Tq=({a}*Hq+{b})/({c}*Hq+{d})')
    pari('Ft=subst(sqrt(q*deriv(Tq,q)/Tq),q,serreverse(Tq))')
    P2 = f['P2'].replace('t', 'q'); P0 = f['P0'].replace('t', 'q')
    res = pari(f'({P2})*deriv(deriv(Ft,q),q)+({P2})/q*deriv(Ft,q)+({P0})*Ft')
    return int(pari(f'valuation({res},q)')) >= M - 8


def local_solutions(fam, tu, N):
    """A, B (lists of coefficients in Q(t_u) as polmods) with s^rho_i A(s), s^rho_2 B(s) solving (PF) at s = t - t_u."""
    f = FAM[fam]; e = f['e']
    P2 = pari(f'Vecrev(subst({f["P2"]},t,x+{tu}))'); P0 = pari(f'Vecrev(subst({f["P0"]},t,x+{tu}))')
    P1 = pari(f'Vecrev(subst(({f["P2"]})/t,t,x+{tu}))')
    def co(V, k): return V[k] if k < len(V) else 0
    assert co(P2, 0) == 0 and co(P2, 1) == 0
    out = []
    for rho in (Fr(e - 1, 2 * e), Fr(e + 1, 2 * e)):
        r = pari(f'{rho.numerator}/{rho.denominator}')
        I = lambda n: co(P2, 2) * (n + r) * (n + r - 1) + co(P1, 1) * (n + r) + co(P0, 0)
        assert I(0) == 0, ('indicial', fam, rho, I(0))
        a = [pari(1)]
        for n in range(1, N):
            tot = 0
            for k in range(3, len(P2)):
                j = n + 2 - k
                if j >= 0: tot += co(P2, k) * (j + r) * (j + r - 1) * a[j]
            for k in range(2, len(P1)):
                j = n + 1 - k
                if j >= 0: tot += co(P1, k) * (j + r) * a[j]
            for k in range(1, len(P0)):
                j = n - k
                if j >= 0: tot += co(P0, k) * a[j]
            a.append(-tot / I(n))
        out.append(a)
    return out


SOLS = {}


def main(prec=int(os.environ.get('ELL_PREC', 40)), N=int(os.environ.get('ELL_N', 260))):
    res = []
    for fam, z, Bser, l, m, alpha, ealpha, coef in SER:
        f = FAM[fam]; e = f['e']
        print(fam, 'PF check:', check_pf(fam), flush=True)
        num, den = z.numerator, z.denominator
        pol = pari(f'{den}*({f["xnum"]})-({num})*({f["xden"]})')
        for Fp in pari.factor(pol)[0]:
            deg = int(pari.poldegree(Fp)); co = [int(pari.polcoef(Fp, k)) for k in range(deg, -1, -1)]
            roots = mp.polyroots(co, maxsteps=800, extraprec=1000)
            r = [x for x in roots if mp.im(x) > -1e-30][0] if deg > 1 else roots[0]
            tau = solve_tau(fam, r); r = tdata(fam, tau)[0]; lt = lam_at(fam, tau); Dt = disc_of(tau)
            Rl = recog(lt, [r ** k for k in range(deg)])
            print(fam, z, 'factor', Fp, 'D_tau', Dt, 'lambda_tau =', [str(x) for x in Rl], flush=True)
            # compositum Q(t_tau, t_u)
            cp = pari.polcompositum(pari.subst(Fp, 't', 'w'), pari.subst(pari(f['poles']), 't', 'w'), 1)[0]
            Rc, at, bt = cp[0], cp[1], cp[2]
            pr = pari.polredbest(Rc, 1); Rn = pari.subst(pr[0], 'x', 'w'); ch = pari.subst(pari.lift(pr[1]), 'x', 'w')
            at = pari(f'Mod(subst(lift({at}),w,{ch}),{Rn})'); bt = pari(f'Mod(subst(lift({bt}),w,{ch}),{Rn})'); Rc = Rn
            for h in pari.factorpadic(Rc, l, prec)[0]:
                k = int(pari.poldegree(h)); h = pari(h) / pari.pollead(h); hy = pari(f'subst({h},w,y)')
                emb = lambda E: pari.subst(pari.lift(E), 'w', pari(f'Mod(y,{hy})'))
                T = emb(at); TU = emb(bt)
                sv = T - TU; mord = Fr(int(pari(f'valuation(norm({sv}),{l})')), k)
                if mord <= 0: continue
                # exact local solutions over Q(t_u): t_u is a root of poles(t); use the root bt mapped into the factor
                if fam not in SOLS:
                    pari('y0=varlower("y0")')
                    SOLS[fam] = local_solutions(fam, f"Mod(y0,{f['poles'].replace('t', 'y0')})", N)
                A, Bs = SOLS[fam]
                def ev(c):
                    if str(pari.type(c)) != 't_POLMOD': return c
                    L = pari.lift(c)
                    if str(pari.type(L)) != 't_POL': return L
                    v = pari.variable(L)
                    return pari.polcoef(L, 0, v) + pari.polcoef(L, 1, v) * TU
                Av = Ad = Bv = Bd = pari(0); sp = pari(1)
                for n in range(N - 1):
                    Av += ev(A[n]) * sp; Bv += ev(Bs[n]) * sp
                    Ad += ev(A[n + 1]) * (n + 1) * sp; Bd += ev(Bs[n + 1]) * (n + 1) * sp
                    sp *= sv
                lam_t = sum(pari(str(x)) * T ** kk for kk, x in enumerate(Rl))
                AB = Av * Bv; ABd = Ad * Bv + Av * Bd
                tr = 2 * e * (AB + sv * ABd - 2 * sv * lam_t * AB) / (AB + e * sv * (Av * Bd - Ad * Bv))
                sval = pari(f'subst(({f["snum"]})/({f["xden"]}),t,{T})') if False else \
                    pari.subst(pari(f['snum']), 't', T) / pari.subst(pari(f['xden']), 't', T)
                ru = pari.subst(pari(f['snum']), 't', TU) / pari.subst(pari(f['xnum']), 't', TU)
                cst = -(pari(Bser) * pari(f'{num}/{den}') / (2 * sval)) * ru * pari(f'{mord.numerator}/{mord.denominator}') * tr
                cst = pari.lift(cst)
                hi = [pari.polcoef(cst, j, 'y') for j in range(1, k)]
                const = pari.polcoef(cst, 0, 'y')
                okc = all(x == 0 or int(pari.valuation(x, l)) > prec // 2 for x in hi)
                trc = pari.lift(tr); tr0 = pari.polcoef(trc, 0, "y")
                okt = all(x == 0 or int(pari.valuation(x, l)) > prec // 2 for x in [pari.polcoef(trc, j, 'y') for j in range(1, k)])
                const = const + pari(f'O({l}^{prec - 8})')
                # sqrt(m) in Q_l at which alpha = (u + v sqrt m)/w is divisible by l
                u_, v_, w_ = alpha; best = None
                for g in pari.factorpadic(pari(f'X^2-({m})'), l, prec)[0]:
                    rt = -pari.polcoef(g, 0) / pari.polcoef(g, 1); val = int(pari.valuation(u_ + v_ * rt, l))
                    if best is None or val > best[0]: best = (val, rt)
                q = pari.bestappr(const * best[1])
                ent = dict(fam=fam, z=str(z), l=l, factor=str(Fp), D_tau=Dt, deg_h=k, w_l=str(mord),
                           tr_constant=bool(okt), tr_sq=str(pari.bestappr(tr0 ** 2 + pari(f'O({l}^{prec - 8})'))),
                           constant=bool(okc), c_star_sqrt_m=str(q), fitted=str(coef * ealpha / 2),
                           ratio=str(Fr(str(q)) / (coef * ealpha / 2)) if str(pari.type(q)) in ('t_INT', 't_FRAC') else None, e=e)
                ru2 = Fr(str(pari.bestappr(pari.polcoef(pari.lift(ru ** 2), 0, 'y') + pari(f'O({l}^{prec - 8})'))))  # = c_fam
                if str(pari.type(q)) in ('t_INT', 't_FRAC'):
                    cnew = Fr(str(q)) * 2 * f['lam'] * f['m'] ** 2 / (ru2 * e)
                    ent.update(r_u_sq=str(ru2), lam=f['lam'], m=f['m'], c_sqrt_m=str(cnew), match=cnew == coef * ealpha / 2)
                print(ent, flush=True); res.append(ent)
    os.makedirs(os.path.join(ROOT, 'data', 'anomalous', 'outside', 'chain'), exist_ok=True)
    json.dump(res, open(os.path.join(ROOT, 'data', 'anomalous', 'outside', 'chain', 'elliptic_local.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
