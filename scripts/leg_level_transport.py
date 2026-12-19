"""Transport tr(J_u J_tau) at the LEVEL prime (2 for Leg32, 3 for Leg54), round 28.  A variant of leg_g1z_local.py that
only treats the level prime (ONLY=<series index> restricts the series).  The field 'K*tr' is
lam B z/(2(1 - lam z)) tr(J_u J_tau); the field 'c_l' multiplies it by the full position 'w' = rel(tau,u), which is NOT the
local term at the level prime.  The local term is K*tr times max(0, rel - r_0) with r_0 = 1 (Leg32), 3/2 (Leg54), by the
disc analysis in leg_level_prime.py (journal: Proposition prop:Blegl0).  For 1/8748: K*tr = -8/5, rel = 2, c_3 = -4/5.

Original header of leg_g1z_local.py:
Step (B) of (G1_z) for the Legendre-type families Leg32 and Leg54, at the good primes dividing den(z).

Set-up (round 27).  The good family of Leg32 is sum C(2k,k)^3 w^k = 2F1(1/2,1/2;1;t)^2 with 64 w = 4 t (1 - t), t the
Legendre parameter, a Hauptmodul of Gamma_0(4) (t = lambda(2 tau) = u/(1+u), u = 16 eta(4tau)^8/eta(tau)^8).  The good
family of Leg54 is sum C(2k,k)(3k)!/k!^3 w^k = 2F1(1/3,2/3;1;t)^2 with 108 w = 4 t (1 - t), t the cubic parameter, a
Hauptmodul of Gamma_0(3) (t = u/(1+u), u = 27 eta(3tau)^12/eta(tau)^12).  The C-family coordinate is
x = -w/(1 - lam w) = -t(1-t)/(K (1-2t)^2), K = lam/4 = 16, 27, so on the t-line x has degree 2, its fibres are the orbits of
iota: t -> 1-t (the Fricke involution W_4, W_3), and its only pole is the double pole at t_u = 1/2, the fixed point of iota
in the upper half plane: tau_u = i/2 (j = 1728, D_u = -16) and tau_u = i/sqrt3 (j = 54000, D_u = -12).
Since P(x) = (1 - lam x)^2, s = theta_q x/(x F) = 1 - lam x = 1/(1-2t)^2 is rational on the t-line, s(tau) = 1 - lam z on
Z_z = x^{-1}(z), and s ~ r_u x near u with r_u = -lam.

The local term (Proposition prop:Blocfam, whose only family input is r_u):
    c_l = -(B z/(2 s(tau))) r_u ord_l(t_tau - 1/2) tr(J_u J_tau) = (lam B z / (2 (1 - lam z))) ord_l(t_tau - 1/2) tr(J_u J_tau),
for l | den(z), l not the level prime (2 for Leg32, 3 for Leg54).  J_P = Pi_{Fil^1} - Pi_{L_2}, transported l-adically
along the residue disc of the pole by the local solutions of the Picard--Fuchs equation
    t(1-t) f'' + (1-2t) f' - a(1-a) f = 0,   a = 1/2, 1/3,
at t = 1/2, which is an ordinary point.  lambda_P (second eigenline nabla omega - lambda omega) is computed from tau alone
and recognised in Q(t_P) by lindep, as in scripts/families_g1z_local.py.

Comparison: rational W_z: c_l against the fit coefficient q_l of data/anomalous/fit_p2.json (same normalization as the
families: for L9 at 1/640332 the fit has q7 = -20, q11 = 16, the local terms of prop:Blocfam).  Twisted W_z (F = Q(sqrt m)
real): c_l lies in Q sqrt(m); at l inert or ramified in F it must vanish (lem:kummertw(b)).

Usage: python3 scripts/leg_g1z_local.py   (cypari2, mpmath)  -> data/anomalous/outside/leg_g1z_local.json
"""
import os, json, sys
from fractions import Fraction as Fr
import mpmath as mp
import cypari2

pari = cypari2.Pari(); pari.allocatemem(2 * 10 ** 9); pari.set_real_precision(340)
mp.mp.dps = 320
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')

FAM = {
    'L32': dict(lam=64, c=256, a=Fr(1, 2), eta={1: -8, 4: 8}, sgn=16, level={2}, Du=-16),
    'L54': dict(lam=108, c=729, a=Fr(1, 3), eta={1: -12, 3: 12}, sgn=27, level={3}, Du=-12),
}
SER = {53: ('L32', Fr(-1, 192), 1, 4), 54: ('L32', Fr(1, 576), 1, 8), 55: ('L32', Fr(-1, 4032), 1, 8),
       56: ('L54', Fr(-1, 108), 1, 3), 57: ('L54', Fr(1, 300), 1, 32), 58: ('L54', Fr(-1, 1350), 13, 81),
       59: ('L54', Fr(1, 1836), 11, 96), 60: ('L54', Fr(-1, 3267), 2, 15), 61: ('L54', Fr(1, 8748), 17, 160),
       62: ('L54', Fr(1, 110700), 527, 6144), 63: ('L54', Fr(1, 326700), 1427, 18144),
       64: ('L54', Fr(1, 27000108), 87659, 1500000)}


def cn(fam, n): return sum(e for d, e in FAM[fam]['eta'].items() if n % d == 0)


def tdata(fam, tau):
    """t, theta log t, theta^2 log t at tau, from u = sgn q prod (1-q^n)^{c_n} and t = u/(1+u)."""
    q = mp.exp(2j * mp.pi * tau); lu = mp.log(FAM[fam]['sgn']) + 2j * mp.pi * tau
    L1 = mp.mpf(1); L2 = mp.mpf(0); qn = q; n = 1; eps = mp.mpf(10) ** (-mp.mp.dps - 10)
    while abs(qn) > eps:
        c = cn(fam, n)
        if c:
            lu += c * mp.log(1 - qn); L1 -= c * n * qn / (1 - qn); L2 -= c * n * n * qn / (1 - qn) ** 2
        qn *= q; n += 1
    u = mp.exp(lu); t = u / (1 + u)
    M1 = L1 / (1 + u); M2 = L2 / (1 + u) - u * L1 * L1 / (1 + u) ** 2
    return t, M1, M2


def tfun(fam, tau): return tdata(fam, tau)[0]


def lam_at(fam, tau):
    t, L1, L2 = tdata(fam, tau)
    th = t * L1; p2 = t * (1 - t); p1 = 1 - 2 * t
    return ((L1 * L1 + L2) / (t * L1 * L1) - p1 / p2) / 2 + 1 / (2j * mp.pi * th * 2j * mp.im(tau))


def solve_tau(fam, r):
    def newton(tau, its, tol):
        for _ in range(its):
            if mp.im(tau) < 0.01: return None
            t, L1, _ = tdata(fam, tau)
            st = (t - r) / (2j * mp.pi * t * L1)
            if abs(st) > 0.05: st = st * 0.05 / abs(st)
            tau -= st
            if abs(st) < tol: return tau
        return None
    dps = mp.mp.dps; mp.mp.dps = 40; best = None
    starts = [mp.mpc(x / 24, y) for y in (0.5, 0.35, 0.25, 0.18, 0.12, 0.08, 0.05) for x in range(-12, 13)]
    for s0 in starts:
        tt = newton(mp.mpc(s0), 200, mp.mpf(10) ** -30)
        if tt is not None and abs(tfun(fam, tt) - r) < 1e-25: best = tt; break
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
    tr_, ti_ = mp.nstr(mp.re(tau), 310), mp.nstr(mp.im(tau), 310)
    a, b, c = [int(x) for x in pari(f'lindep([({tr_}+I*({ti_}))^2,({tr_}+I*({ti_})),1])')]
    return b * b - 4 * a * c


def check_pf(fam, M=120):
    f = FAM[fam]; a = f['a']
    prod = '*'.join(f'(1-q^{n}+O(q^{M}))^({cn(fam, n)})' for n in range(1, M) if cn(fam, n))
    pari(f'Uq={f["sgn"]}*q*{prod}'); pari('Tq=Uq/(1+Uq)')
    pari('Fq=sqrt(q*deriv(Tq,q)/(Tq*(1-Tq)))')
    pari('Ft=subst(Fq,q,serreverse(Tq))')
    res = pari(f'q*(1-q)*deriv(deriv(Ft,q),q)+(1-2*q)*deriv(Ft,q)-({a.numerator}/{a.denominator})*(1-{a.numerator}/{a.denominator})*Ft')
    ok = all(pari(f'polcoef({res},{n},q)') == 0 for n in range(M - 5))
    # also: the good family is F^2 in w = t(1-t)/K'
    return ok


def local_solutions(fam, N):
    """phi_A = 1 + O(s^2), phi_B = s + O(s^2) at t = 1/2 + s: (1/4 - s^2) f'' - 2 s f' - a(1-a) f = 0, i.e.
    a_{n+2} = 4 (n(n+1) + a(1-a)) a_n / ((n+1)(n+2))."""
    a = FAM[fam]['a']; k0 = a * (1 - a); sols = []
    for init in ((Fr(1), Fr(0)), (Fr(0), Fr(1))):
        A = list(init)
        for n in range(N - 2): A.append(4 * (n * (n + 1) + k0) * A[n] / ((n + 1) * (n + 2)))
        sols.append(A)
    return sols


def fits():
    out = {}
    for e_ in json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_p2.json'))):
        if 53 <= e_['i'] <= 64: out[e_['i']] = (e_['status'], e_['coef'], e_['D'])
    return out


def main(prec=int(os.environ.get('LEG_PREC', 40)), N=int(os.environ.get('LEG_N', 400))):
    F = fits(); out = {'pf_checked': {}, 'poles': {}, 'series': []}
    sols, lamu = {}, {}
    for fam in FAM:
        out['pf_checked'][fam] = check_pf(fam)
        tauu = solve_tau(fam, mp.mpf(1) / 2)
        lu = recog(lam_at(fam, tauu), [mp.mpf(1)])[0]
        lamu[fam] = lu; sols[fam] = local_solutions(fam, N)
        out['poles'][fam] = {'tau_u': mp.nstr(tauu, 25), 'D_u': disc_of(tauu), 'lambda_u': str(lu)}
        print(fam, 'PF', out['pf_checked'][fam], out['poles'][fam], flush=True)
    for i, (fam, z, A, B) in [(k_, v_) for k_, v_ in SER.items() if str(k_) in os.environ.get('ONLY', str(k_))]:
        f = FAM[fam]; lam = f['lam']; K = lam // 4; num, den = z.numerator, z.denominator
        status, coef, D = F[i]
        ells = [int(l) for l in pari.factor(den)[0] if int(l) in f['level']]
        pol = pari(f'{den}*t*(1-t)+{K}*({num})*(1-2*t)^2')
        srec = {'i': i, 'fam': fam, 'z': str(z), 'A': A, 'B': B, 'D_series': D, 'fit': coef, 'fit_status': status, 'ells': {}}
        pref = Fr(lam) * B * z / (2 * (1 - lam * z))
        for Fp in pari.factor(pol)[0]:
            deg = int(pari.poldegree(Fp)); co = [int(pari.polcoef(Fp, k)) for k in range(deg, -1, -1)]
            r = sorted(mp.polyroots(co, maxsteps=800, extraprec=1000), key=lambda v: mp.im(v))[-1] if deg > 1 else mp.mpf(-co[1]) / co[0]
            tau = solve_tau(fam, r); r = tfun(fam, tau); lt = lam_at(fam, tau); Dt = disc_of(tau)
            Rl = recog(lt, [r ** k for k in range(deg)])
            srec['D_tau'] = Dt; srec['lambda_tau'] = [str(x) for x in Rl]
            for l in ells:
                for h in pari.factorpadic(Fp, l, prec)[0]:
                    k = int(pari.poldegree(h)); h = pari(h) / pari.pollead(h)
                    hy = pari(f'subst({h},t,y)'); T = pari(f'Mod(y,{hy})')
                    sv = T - pari('1/2'); mord = Fr(int(pari(f'valuation(norm({sv}),{l})')), k)
                    if mord <= 0: continue
                    ys = sols[fam]; Aa = Bb = Ad = Bd = pari(0); sp_ = pari(1)
                    for n in range(N - 1):
                        a0, a1 = ys[0][n], ys[1][n]; d0, d1 = ys[0][n + 1] * (n + 1), ys[1][n + 1] * (n + 1)
                        Aa += pari(f'{a0.numerator}/{a0.denominator}') * sp_; Bb += pari(f'{a1.numerator}/{a1.denominator}') * sp_
                        Ad += pari(f'{d0.numerator}/{d0.denominator}') * sp_; Bd += pari(f'{d1.numerator}/{d1.denominator}') * sp_
                        sp_ *= sv
                    lam_t = sum(pari(f'{x.numerator}/{x.denominator}') * T ** kk for kk, x in enumerate(Rl))
                    lu = pari(f'{lamu[fam].numerator}/{lamu[fam].denominator}')
                    Dg = pari('[1,0;0,-1]')
                    Mu = pari.matrix(2, 2, [1, -lu, 0, 1])
                    Mt = pari.matrix(2, 2, [Aa, Ad - lam_t * Aa, Bb, Bd - lam_t * Bb])
                    tr = pari.trace(Mu * Dg * Mu ** -1 * Mt * Dg * Mt ** -1)
                    cl = pari.lift(pari(f'{pref.numerator}/{pref.denominator}') * pari(str(mord)) * tr)
                    hi = [pari.polcoef(cl, j, 'y') for j in range(1, k)]
                    const = pari.polcoef(cl, 0, 'y')
                    okc = all(x == 0 or int(pari.valuation(x, l)) > prec // 2 for x in hi)
                    const = const + pari(f'O({l}^{prec - 8})')
                    sq = pari.bestappr(const ** 2); rat = pari.bestappr(const)
                    ent = {'factor': str(Fp), 'deg_h': k, 'w': str(mord), 'constant': bool(okc), 'c_l^2': str(sq), 'K*tr': str(pari.bestappr(pari.polcoef(pari.lift(pari(f'{pref.numerator}/{pref.denominator}')*tr),0,'y')+pari(f'O({l}^{prec//2})')))}
                    if str(pari.type(sq)) in ('t_INT', 't_FRAC') and int(pari.issquare(sq)):
                        ent['c_l'] = str(rat); ent['pred'] = coef.get(f'q{l}', '0') if not any(kk[0] == 'b' for kk in coef) else 'twisted'
                        if ent['pred'] != 'twisted': ent['match'] = Fr(ent['c_l']) == Fr(ent['pred'])
                    srec['ells'].setdefault(str(l), []).append(ent)
                    print(i, fam, z, 'l =', l, 'D_tau', Dt, ent, flush=True)
        out['series'].append(srec)
    os.makedirs(os.path.join(ROOT, 'data', 'anomalous', 'outside'), exist_ok=True)
    with open(os.path.join(ROOT, 'data', 'anomalous', 'outside', 'leg_level_transport_' + os.environ.get('ONLY', 'all') + '.json'), 'w') as fh:
        json.dump(out, fh, indent=1)


if __name__ == '__main__':
    main()
