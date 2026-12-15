"""Step (B) of (G1_z) at the level primes of L8 (l = 2) and L9 (l = 3): positions, transports and the side-branch formula.

For each series z of L8 (12,4,32) and L9 (9,3,27) whose fit is exact (fit_cm.json status n/n) and each l-adic point tau of
Z_z = x^{-1}(z), with the poles u = +-1/sqrt(c), the script computes

  rel(tau,u) = ord_l(t_tau/t_u - 1)    (all points and both poles lie on the circle |t| = |t_u|: ord_2 t = -5/2 for L8,
                                         ord_3 t = -3/2 for L9),
  R          = the radius of the l-adic disc around u on which the power-series solutions of PF at t_u converge, in the
               same units (R = 1 for L8 at 2, R = 3/4 for L9 at 3; read off ord_l of the 600th coefficient and printed),
  X_u        = -(B z / (2 s(tau))) r_u tr(J_u J_tau), with J transported by those series (only when rel > R),

and the side-branch value  c_l^disc = sum_u max(0, rel(tau,u) - R) X_u,  i.e. the recipe of prop:Bl511(b) with the branch
measured from the boundary of the disc of convergence.  It compares c_l^disc with ord_l W_z.

Result: at l = 3 the three L9 series give c_3^disc = 0, 0, 2 = ord_3 W_z.  At l = 2 the L8 series give 0, 0, 0, -1/3, 0
against -1, 3, 2, -1, 10/3: there the points sit between the two pole discs, on the annulus 0 < rel < 1 around both poles,
where PF has no solutions of Kummer type x^a * Laurent for a in {1/2, 1/3, 2/3, 1/4, 3/4} (checked here as well), so the
monodromy of V there is wild and the transport across it is not available by this method.

Usage: python3 scripts/families_l8_l9_level.py  -> data/anomalous/families/g1z/level_l8_l9.json  (cypari2, mpmath; ~10 min)
"""
import os, sys, json, importlib.util
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('fam', os.path.join(HERE, 'families_g1z_local.py'))
F = importlib.util.module_from_spec(spec); spec.loader.exec_module(F)
pari, mp = F.pari, F.mp
N = 600; PREC = 80
FAMS = {'L8': 2, 'L9': 3}


def radius(fam, sols, l):
    """lower slope of ord_l of the Taylor coefficients at t_u, as rel = ord(t/t_u - 1): R = -(slope) - ord t_u ... in rel units"""
    a, b, c = F.FAM[fam]['abc']
    out = []
    for S in sols:
        x0, x1 = S[N - 1]; nm = x0 * x0 - x1 * x1 / c
        out.append(Fr(int(pari.valuation(pari(f'{nm.numerator}/{nm.denominator}'), l)), 2 * (N - 1)))
    ordtu = Fr(-int(pari.valuation(c, l)), 2)
    # the series sum a_n (t - t_u)^n converges for ord(t - t_u) > -lim ord(a_n)/n, i.e. rel > -lim - ord t_u
    return [float(-o - ordtu) for o in out]


def laurent_test(fam, l, alphas=('1/2', '1/3', '2/3', '1/4', '3/4'), K=1500, M=120):
    """Kummer-type solutions w^a L(w), w = t - t_u, on the annulus 0 < rel < 1: kill the two dominant backward directions
    and report ord c_n + n rho at the two ends for rho in the middle of the annulus (both must be large for a solution)."""
    a, b, c = F.FAM[fam]['abc']
    # the operator times w^2 in theta = w d/dw, w = t - t_u, y = sqrt(c)*... as sum_i w^i P_i(theta) (computed with sympy)
    P = {'L8': ['th*(-3+2*y)*(th-1)/8', '-th^2*(-4+3*y)', '4*(-1+y)*(3*th^2+3*th+1)', '32*(th+1)^2'],
         'L9': ['th*(-3+2*y)*(th-1)/9', '-2*th^2*(-2+y)', '3*(-1+y)*(3*th^2+3*th+1)', '27*(th+1)^2']}[fam]
    mod = {'L8': 'y^2-2', 'L9': 'y^2-3'}[fam]
    one = pari(f'Mod(1+O({l}^{K}),{mod})')
    ev = lambda i, x: pari.subst(pari(P[i]), 'th', x) * one
    def val(e):
        e = pari.lift(e)
        if e == 0: return 10 ** 9
        return min(float(pari.valuation(pari.polcoef(e, j, 'y'), l)) + j / 2
                   for j in range(2) if pari.polcoef(e, j, 'y') != 0)
    ordtu = -float(Fr(int(pari.valuation(c, l)), 2)); rho = ordtu + 0.5          # rel = 1/2
    res = {}
    for al in alphas:
        alp = pari(al); B = []
        for seed in range(3):
            cc = {0: 0 * one, 1: 0 * one, 2: 0 * one}; cc[seed] = one
            for n in range(3, M + 1): cc[n] = -sum(ev(i, n - i + alp) * cc[n - i] for i in (1, 2, 3)) / ev(0, n + alp)
            for n in range(2, -M - 1, -1): cc[n - 3] = -sum(ev(i, n - i + alp) * cc[n - i] for i in (0, 1, 2)) / ev(3, n - 3 + alp)
            B.append(cc)
        x = pari.matker(pari.matrix(2, 3, [B[i][n] for n in (-M, -M + 1) for i in range(3)]))
        x = [pari.component(pari.component(x, 1), j + 1) for j in range(3)]
        comb = {n: sum(x[i] * B[i][n] for i in range(3)) for n in (-M // 2, M)}
        res[al] = {'ord c_n + n rho at n=-M/2': round(val(comb[-M // 2]) + (-M // 2) * rho, 1), 'at n=M': round(val(comb[M]) + M * rho, 1)}
    return res


def run():
    data = json.load(open(os.path.join(F.ROOT, 'data', 'anomalous', 'fit_cm.json')))
    out = {'radius_rel': {}, 'laurent_test_annulus': {}, 'series': []}
    for fam, l in FAMS.items():
        a, b, c = F.FAM[fam]['abc']
        sols = F.local_solutions(fam, N); Np = F.Npoly(fam)
        rr = radius(fam, sols, l); out['radius_rel'][fam] = rr
        R = Fr(1) if fam == 'L8' else Fr(3, 4)
        assert all(abs(x - float(R)) < 0.02 for x in rr), rr
        print(fam, 'radius of the pole disc (rel units):', rr, '->', R, flush=True)
        # lambda_u = l0 + l1 t_u, from the earlier run (scripts/families_g1z_local.py, local_terms_<fam>.json)
        LU = json.load(open(os.path.join(F.OUT, f'local_terms_{fam}.json')))['poles'][fam]['lambda_u = l0 + l1 t_u']
        for rec in data:
            if rec.get('fam', '').split()[0] != fam: continue
            st = rec['status'].split('/')
            if st[0] != st[1]: continue
            z = Fr(rec['z']); B = rec['B']; num, den = z.numerator, z.denominator
            target = Fr(rec['coef'].get(f'q{l}', '0'))
            pol = pari(f'{den}*t*(1-({a})*t+({c})*t^2)-({num})*(1-({c})*t^2)^2')
            srec = {'fam': fam, 'z': str(z), 'B': B, 'ord_l W_z': str(target), 'points': []}
            for Fp in pari.factor(pol)[0]:
                deg = int(pari.poldegree(Fp)); co = [int(pari.polcoef(Fp, k)) for k in range(deg, -1, -1)]
                r = sorted(mp.polyroots(co, maxsteps=800, extraprec=1000), key=abs)[0]
                tau = F.solve_tau(fam, r); r = F.tfun(fam, tau); Dt = F.disc_of(tau)
                Rl = F.recog(F.lam_at(fam, tau), [r ** k for k in range(deg)])
                cp = pari.polcompositum(pari.subst(Fp, 't', 'w'), pari(f'w^2-({c})'), 1)[0]
                Rc, at, bt = cp[0], cp[1], cp[2]
                pr = pari.polredbest(Rc, 1); Rn = pari.subst(pr[0], 'x', 'w'); ch = pari.subst(pari.lift(pr[1]), 'x', 'w')
                at = pari(f'Mod(subst(lift({at}),w,{ch}),{Rn})'); bt = pari(f'Mod(subst(lift({bt}),w,{ch}),{Rn})'); Rc = Rn
                for h in pari.factorpadic(Rc, l, PREC)[0]:
                    k = int(pari.poldegree(h)); h = pari(h) / pari.pollead(h); hy = pari(f'subst({h},w,y)')
                    emb = lambda e: pari.subst(pari.lift(e), 'w', pari(f'Mod(y,{hy})'))
                    T = emb(at); rootc = emb(bt)
                    lam_t = sum(pari(str(x)) * T ** kk for kk, x in enumerate(Rl))
                    sval = pari.subst(Np, 't', T) / (1 - c * T ** 2) ** 2
                    ent = {'D_tau': Dt, 'deg_h': k, 'ord_t': str(Fr(int(pari.valuation(pari.norm(T), l)), k)), 'poles': {}}
                    cl = pari(0)
                    for sg in (1, -1):
                        tu = sg / rootc; sv = T - tu
                        rel = Fr(int(pari.valuation(pari.norm(sv / tu), l)), k); pe = {'rel': str(rel)}
                        if rel > R:
                            A = B_ = Ad = Bd = pari(0); sp_ = pari(1)
                            evq = lambda q: pari(f'{q[0].numerator}/{q[0].denominator}') + pari(f'{q[1].numerator}/{q[1].denominator}') * tu
                            for n in range(N - 1):
                                A += evq(sols[0][n]) * sp_; B_ += evq(sols[1][n]) * sp_
                                Ad += evq(sols[0][n + 1]) * (n + 1) * sp_; Bd += evq(sols[1][n + 1]) * (n + 1) * sp_; sp_ *= sv
                            lu = pari(LU[0]) + pari(LU[1]) * tu; Dg = pari('[1,0;0,-1]')
                            Mu = pari.matrix(2, 2, [1, -lu, 0, 1]); Mt = pari.matrix(2, 2, [A, Ad - lam_t * A, B_, Bd - lam_t * B_])
                            tr = pari.trace(Mu * Dg * Mu ** -1 * Mt * Dg * Mt ** -1)
                            ru = pari.subst(Np, 't', tu) / (tu * (2 - a * tu))
                            X = -(pari(B) * pari(f'{num}/{den}') / (2 * sval)) * ru * tr
                            Xl = pari.lift(X); x0 = pari.polcoef(Xl, 0, 'y')
                            hi = min([10 ** 6] + [int(pari.valuation(pari.polcoef(Xl, j, 'y'), l)) for j in range(1, k) if pari.polcoef(Xl, j, 'y') != 0])
                            assert hi > PREC // 3, hi
                            Xr = Fr(str(pari.bestappr(x0 + pari(f'O({l}^{PREC // 2})'))))
                            pe['X_u'] = str(Xr); pe['branch'] = str(rel - R)
                            cl += pari(f'{(rel - R).numerator}/{(rel - R).denominator}') * pari(f'{Xr.numerator}/{Xr.denominator}')
                        ent['poles']['+' if sg == 1 else '-'] = pe
                    ent['c_l_disc'] = str(Fr(str(cl))); ent['match'] = Fr(str(cl)) == target
                    srec['points'].append(ent)
                    print(fam, z, l, ent, 'target', target, flush=True)
            out['series'].append(srec)
        out['laurent_test_annulus'][fam] = laurent_test(fam, l)
        print(fam, 'Kummer test on 0 < rel < 1:', out['laurent_test_annulus'][fam], flush=True)
    with open(os.path.join(F.OUT, 'level_l8_l9.json'), 'w') as fh: json.dump(out, fh, indent=1, default=str)


if __name__ == '__main__':
    run()
