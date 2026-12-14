"""Step (B) of (G1_z) at the level primes l = 2, 3 for the families on X_0(6): 6A (7,2,-8) and (17,6,72), with (10,3,9)
as control.  Lemma lem:annulusN is a statement about the supersingular annulus A_l of X_0(6) and the local system
V = End^0 of the period local system, which is the same for all three families up to a rank-one twist that cancels in End.
So the local term is computed in the (10,3,9) coordinate t0, with the machinery of scripts/b_local_2_3.py:

  c_l = -(B z / (2 s(tau))) * sum_u r_u * [ G_T(p_tau, p_u) * avg_j tr(J_u P^(j) J_tau)  +  i_l(tau,u) * tr(J_u P^(0) J_tau) ],

with s, r_u, B, z those of the family (as in scripts/families_g1z_local.py), p_P = ord_l xi(P) the position in A_l
(xi = t0 - 1 at 2, xi = 1/t0 at 3), i_l = max(0, ord_l(xi_tau/xi_u - 1)), and J_P computed in the (10,3,9) frame from
lambda^{(10,3,9)}(P), recognised in Q(t(P)) by lindep (the one numerical input, as in prop:Bl23).
t0 = M(t) for an explicit Mobius map M, read off the q-expansions.

Usage: python3 scripts/families_level_primes.py [fam ...]  -> data/anomalous/families/g1z/level_primes.json
"""
import os, sys, json, importlib.util
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
def load(name, fn):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fn)); m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m); return m
B23 = load('b23', 'b_local_2_3.py')
F = load('fam', 'families_g1z_local.py')
mp, pari = F.mp, F.pari
mp.mp.dps = 320; pari.set_real_precision(340)
PREC = B23.PREC
OUT = F.OUT
REF = '(10,3,9)'


def mobius(fam, M=60):
    """t0 = alpha t / (1 + beta t) as power series identity in q; returns (alpha, beta) and checks it to O(q^M)."""
    def ser(f):
        d = F.FAM[f]
        prod = '*'.join(f'(1-q^{n}+O(q^{M}))^({F.cn(f, n)})' for n in range(1, M) if F.cn(f, n))
        return pari(f'{d["sgn"]}*q*{prod}')
    T0, T = ser(REF), ser(fam)
    alpha = pari.polcoef(T0, 1, 'q') / pari.polcoef(T, 1, 'q')
    D = 1 / T0 - 1 / (alpha * T)
    beta = pari.polcoef(D, 0, 'q') * alpha
    chk = 1 / T0 - 1 / (alpha * T) - beta / alpha
    assert all(pari.polcoef(chk, n, 'q') == 0 for n in range(-1, M - 3)), fam
    return Fr(str(alpha)), Fr(str(beta))


def root_one(r, n, its=12):
    """the n-th root of r == 1 that is == 1 (n prime to l), by Newton's method from 1 (quadratic convergence)."""
    f = r ** 0
    for _ in range(its): f = f - (f ** n - r) / (n * f ** (n - 1))
    return f


WP = 420     # l-adic working precision of the points; the disc series below lose about ord_l(N!) digits


def disc_frame(l, X0, lam0, Xs, lams, N=400):
    """Horizontal frames at X0 and at the points Xs of its residue disc, from the power-series solutions of the
    (10,3,9) operator in the annulus coordinate X at X0 (an ordinary point): rows [phi, dphi/dt - lam phi]."""
    from math import comb
    qs = B23.transformed(B23.SETUP[l][0])
    def shift(cs):
        out = [X0 * 0 for _ in cs]
        for k, ck in enumerate(cs):
            for j in range(k + 1):
                out[j] = out[j] + pari(f'{ck.numerator}/{ck.denominator}') * comb(k, j) * X0 ** (k - j)
        return out
    q2, q1, q0 = (shift(c) for c in qs); i0 = 1 / q2[0]
    sols = []
    for init in ((1, 0), (0, 1)):
        A = [X0 ** 0 * init[0], X0 ** 0 * init[1]]
        for n in range(N - 2):
            tot = X0 * 0
            for k in range(1, len(q2)):
                j = n - k + 2
                if j >= 0: tot = tot + j * (j - 1) * q2[k] * A[j]
            for k in range(len(q1)):
                j = n - k + 1
                if j >= 0: tot = tot + j * q1[k] * A[j]
            for k in range(len(q0)):
                j = n - k
                if j >= 0: tot = tot + q0[k] * A[j]
            A.append(-tot * i0 / ((n + 2) * (n + 1)))
        sols.append(A)
    def frame(X, lam):
        s = X - X0; rows = []
        for A in sols:
            ph = X0 * 0; dph = X0 * 0; sp_ = X0 ** 0
            for n in range(N - 1):
                ph = ph + A[n] * sp_; dph = dph + (n + 1) * A[n + 1] * sp_; sp_ = sp_ * s
            rows += [ph, dph / B23.dtdX(l, X) - lam * ph]
        return pari.matrix(2, 2, rows)
    return frame(X0, lam0), [frame(X, lm) for X, lm in zip(Xs, lams)]


def gauge(fam, al, be, t, lam):
    """lambda in the (10,3,9) frame from lambda in the family's frame at the point with family coordinate t."""
    a, b, c = F.FAM[fam]['abc']; al = mp.mpf(al.numerator) / al.denominator; be = mp.mpf(be.numerator) / be.denominator
    t0 = al * t / (1 + be * t); dt0 = al / (1 + be * t) ** 2          # dt0/dt
    lg = lambda tt: mp.log(al / (1 + be * tt) ** 2) * (-1) + mp.log(al * tt / (1 + be * tt) * (1 - 10 * al * tt / (1 + be * tt) + 9 * (al * tt / (1 + be * tt)) ** 2)) - mp.log(tt * (1 - a * tt + c * tt * tt))
    dlg_dt = mp.diff(lg, t)
    return lam / dt0 - dlg_dt / dt0 / 2


def run(fams):
    data = json.load(open(os.path.join(F.ROOT, 'data', 'anomalous', 'fit_cm.json')))
    sols = {l: B23.laurent(l, int(PREC * 1.6) + 20) for l in (2, 3)}
    res = {'mobius': {}, 'poles': {}, 'series': []}
    S = pari('[1,0;0,-1]')
    for fam in fams:
        a, b, c = F.FAM[fam]['abc']
        al, be = mobius(fam); res['mobius'][fam] = f't0 = {al} t / (1 + {be} t)'
        print(fam, res['mobius'][fam], flush=True)
        # poles: lambda^{ref} = l0 + l1 t_u, t_u = +-1/sqrt(c)
        rc = mp.sqrt(mp.mpf(c)) if c > 0 else mp.sqrt(mp.mpc(c))
        pts = []
        for tu in (1 / rc, -1 / rc):
            tauu = F.solve_tau(fam, tu); pts.append((F.tfun(fam, tauu), F.lam_at(REF, tauu), tauu))
        bb = (pts[0][1] - pts[1][1]) / (pts[0][0] - pts[1][0]); aa = pts[0][1] - bb * pts[0][0]
        LU = F.recog(aa, [mp.mpf(1)]) + F.recog(bb, [mp.mpf(1)])
        DU = [F.disc_of(x[2]) for x in pts]
        res['poles'][fam] = {'lambda_ref(u) = l0 + l1 t_u': [str(x) for x in LU], 'D_u (t_u=+1/sqrt c, -1/sqrt c)': DU}
        print(fam, 'poles', res['poles'][fam], flush=True)
        Np = F.Npoly(fam)
        for rec in data:
            if rec.get('fam', '').split()[0] != fam: continue
            st = rec['status'].split('/')
            if st[0] != st[1]: continue
            z = Fr(rec['z']); B = rec['B']; D = rec['D']; coef = rec['coef']; num, den = z.numerator, z.denominator
            pol = pari(f'{den}*t*(1-({a})*t+({c})*t^2)-({num})*(1-({c})*t^2)^2')
            srec = {'z': str(z), 'B': B, 'D': D, 'fit': coef, 'ells': {}}
            for Fp in pari.factor(pol)[0]:
                deg = int(pari.poldegree(Fp)); co = [int(pari.polcoef(Fp, k)) for k in range(deg, -1, -1)]
                r = sorted(mp.polyroots(co, maxsteps=800, extraprec=1000), key=abs)[0]
                tau = F.solve_tau(fam, r); r = F.tfun(fam, tau); Dt = F.disc_of(tau)
                Rl = F.recog(F.lam_at(REF, tau), [r ** k for k in range(deg)])
                # the recognised value is the gauge transform of the family's lambda (exact by lem:lamfam):
                # omega_fam = g omega_ref, g^2 = (dt/dt0) t0(1-10t0+9t0^2) / (t(1-at+ct^2)), so
                # lambda_ref = lambda_fam dt/dt0 - (1/2) d/dt0 log g^2
                lr = sum(mp.mpf(x.numerator) / x.denominator * r ** k for k, x in enumerate(Rl))
                assert abs(gauge(fam, al, be, r, F.lam_at(fam, tau)) - lr) < mp.mpf(10) ** -280
                if int(pari.issquare(c)):
                    Rc = pari.subst(Fp, 't', 'w'); at = pari(f'Mod(w,{Rc})'); bt = pari(int(pari.sqrtint(c)))
                else:
                    cp = pari.polcompositum(pari.subst(Fp, 't', 'w'), pari(f'w^2-({c})'), 1)[0]
                    Rc, at, bt = cp[0], cp[1], cp[2]
                # an integral, reduced primitive element, so that the l-adic coordinates are well conditioned
                if int(pari.poldegree(Rc)) > 1:
                    pr = pari.polredbest(Rc, 1); Rn = pari.subst(pr[0], 'x', 'w'); ch = pari.subst(pari.lift(pr[1]), 'x', 'w')
                    mv = lambda el: pari(f'Mod(subst(lift({el}),w,{ch}),{Rn})') if str(pari.type(el)) == 't_POLMOD' else el
                    at, bt, Rc = mv(at), mv(bt), Rn
                for l in (2, 3):
                    e = B23.SETUP[l][2]; T_ = B23.SETUP[l][3]; ks = B23.SETUP[l][1]; ex = Fr(ks[1] - ks[0], e)
                    for h in pari.factorpadic(Rc, l, WP)[0]:
                        k = int(pari.poldegree(h)); h = pari(h) / pari.pollead(h); hy = pari(f'subst({h},w,y)')
                        emb = lambda el: pari.subst(pari.lift(el), 'w', pari(f'Mod(y,{hy})')) if str(pari.type(el)) == 't_POLMOD' else pari(el) * pari(f'Mod(1,{hy})')
                        T = emb(at); rootc = emb(bt)
                        mob = lambda t: pari(f'{al.numerator}/{al.denominator}') * t / (1 + pari(f'{be.numerator}/{be.denominator}') * t)
                        val = lambda g: Fr(10 ** 6) if g == 0 else Fr(int(pari.valuation(pari.norm(g), l)), k)
                        Xt = B23.Xof(l, mob(T)); pt = val(Xt)
                        ent = {'factor': str(Fp), 'deg_h': k, 'D_tau': Dt, 'p_tau': str(pt), 'pairs': {}}
                        lam_t = sum(pari(str(x)) * T ** kk for kk, x in enumerate(Rl))
                        Nt = B23.Nmat(l, sols[l], Xt, lam_t) if 0 < pt < T_ else None
                        sval = pari.subst(Np, 't', T) / (1 - c * T ** 2) ** 2
                        cl = pari(0)
                        for sg in (1, -1):
                            tu = sg / rootc; Xu = B23.Xof(l, mob(tu)); pu = val(Xu)
                            lam_u = pari(str(LU[0])) + pari(str(LU[1])) * tu
                            ru = pari.subst(Np, 't', tu) / (tu * (2 - a * tu))
                            ii = max(Fr(0), val(Xt / Xu - 1)) if (pt == pu) else Fr(0)
                            G = B23.green(l, pt, pu) if (0 < pt < T_ and 0 < pu < T_) else Fr(0)
                            pr = {'p_u': str(pu), 'green': str(G), 'i_l': str(ii)}
                            if ii and Nt is None:
                                # tau and u share a residue disc of an end component (off A_l): constant V on the disc,
                                # side branch of length i_l (the recipe of prop:Bl511(b) in the good coordinate xi)
                                Fu, (Ft,) = disc_frame(l, Xu, lam_u, [Xt], [lam_t])
                                trd = pari.trace(Fu * S * Fu ** -1 * Ft * S * Ft ** -1)
                                cl += -(pari(str(B)) * pari(f'{num}/{den}') / (2 * sval)) * ru * pari(f'{ii.numerator}/{ii.denominator}') * trd
                                pr['disc_term'] = True; ent['disc_case'] = True
                            elif G or ii:
                                Nu = B23.Nmat(l, sols[l], Xu, lam_u)
                                Ju = Nu * S * Nu ** -1; Jt = Nt * S * Nt ** -1
                                A_ = Ju[0, 0] * Jt[0, 0] + Ju[1, 1] * Jt[1, 1]; Bb = Ju[0, 1] * Jt[1, 0]; Dd = Ju[1, 0] * Jt[0, 1]
                                w = pari(f'{G.numerator}/{G.denominator}') * A_
                                if ii:
                                    assert ex.numerator == 1; f = root_one(Xt / Xu, ex.denominator)
                                    w += pari(f'{ii.numerator}/{ii.denominator}') * (A_ + Bb * f + Dd / f)
                                cl += -(pari(str(B)) * pari(f'{num}/{den}') / (2 * sval)) * ru * w
                            ent['pairs']['+' if sg == 1 else '-'] = pr
                        cl = pari.lift(cl)
                        hi = [pari.polcoef(cl, j, 'y') for j in range(1, k)]
                        const = pari.polcoef(cl, 0, 'y')
                        ent['constant'] = all(x == 0 or int(pari.valuation(x, l)) > PREC // 2 for x in hi)
                        if const != 0: const = const + pari(f'O({l}^{PREC // 2})')
                        sq2 = pari.bestappr(const ** 2) if const != 0 else pari(0)
                        ent['c_l^2'] = str(sq2)
                        twisted = any(kk.startswith('b') for kk in coef)
                        if const == 0 or (str(pari.type(sq2)) in ('t_INT', 't_FRAC') and int(pari.issquare(sq2)) and not twisted):
                            ent['c_l'] = str(pari.bestappr(const)) if const != 0 else '0'
                            if not twisted: ent['pred'] = coef.get(f'q{l}', '0')
                            else:
                                key = [kk for kk in coef if kk.startswith(f'b{l}^')]
                                ent['pred'] = '0' if not key else 'nonzero ' + key[0]
                            ent['match'] = ent['pred'] == '0' and ent['c_l'] == '0' if twisted else Fr(ent['c_l']) == Fr(ent['pred'])
                        else:
                            m = D // 4 if D % 4 == 0 else D
                            key = [kk for kk in coef if kk.startswith(f'b{l}^')]
                            if key:
                                ee = int(key[0].split('^')[1].split('[')[0]); uvw = tuple(int(x) for x in key[0].split('[')[1].rstrip(']').split(','))
                                sq = F.find_root_padic(m, l, uvw, PREC)
                                q = pari.bestappr(const * sq)
                                ent['c_l*sqrt(m)'] = str(q); ent['pred'] = str(Fr(coef[key[0]]) * ee / 2)
                                ent['match'] = str(pari.type(q)) in ('t_INT', 't_FRAC') and Fr(str(q)) == Fr(ent['pred'])
                            else:
                                ent['c_l*sqrt(m)'] = 'no fitted element'; ent['match'] = False
                        srec['ells'].setdefault(str(l), []).append(ent)
                        print(fam, z, l, {kk: ent[kk] for kk in ent if kk != 'factor'}, flush=True)
            res['series'].append(dict(fam=fam, **srec))
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'level_primes' + ('_' + '_'.join(fams) if len(fams) < 3 else '') + '.json'), 'w') as fh:
        json.dump(res, fh, indent=1, default=str)
    allm = [e['match'] for s in res['series'] for l in s['ells'].values() for e in l]
    print('matches', sum(1 for x in allm if x), 'of', len(allm), flush=True)


if __name__ == '__main__':
    run(sys.argv[1:] or [REF, '6A', '(17,6,72)'])
