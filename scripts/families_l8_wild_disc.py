"""L8 at l = 2: the local term on the disc Delta = {rel(t, u) > 1/2} around the poles.

The 3-torsion (Hesse) cover shows that V = Sym^2 H^1 is constant on Delta (see families_l8_level_cover.py), and Delta
contains both poles and every point of Z_z.  The horizontal sections of H^1 at u converge only on rel > 1 (a quadratic
twist, invisible on Sym^2), but every entry of J_tau = M_tau diag(1,-1) M_tau^{-1} is a quadratic expression in them,
so it is computed from the Cauchy products of the two solution series, which converge on Delta.  For each point and each
pole the script computes

  X_u = -(B z / (2 s(tau))) r_u tr(J_u J_tau)       (as in families_l8_l9_level.py, now for every rel > 1/2)

and  c_2 = sum_u (rel(tau, u) - 1/2) X_u,  the recipe of prop:Bl511(b) with the branch measured from the boundary
point zeta of Delta, where the invariants vanish.  It also prints the radius of convergence of the product series.
Output: data/anomalous/families/g1z/l8_wild_disc.json
"""
import os, json, importlib.util
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('fam', os.path.join(HERE, 'families_g1z_local.py'))
F = importlib.util.module_from_spec(spec); spec.loader.exec_module(F)
pari, mp = F.pari, F.mp
N = int(os.environ.get('L8_N', 700)); PREC = 90; l = 2; fam = 'L8'; R = Fr(1, 2)


def run():
    a, b, c = F.FAM[fam]['abc']
    sols = F.local_solutions(fam, N + 1); Np = F.Npoly(fam)
    md = f'v^2-1/{c}'
    def ser(S, shift=0):
        if shift == 0:
            co = [S[n] for n in range(N)]
        else:
            co = [(S[n + 1][0] * (n + 1), S[n + 1][1] * (n + 1)) for n in range(N)]
        return pari(f'Ser([' + ','.join(f'Mod({x0}+({x1})*v,{md})' for x0, x1 in co) + f'],x)')
    A, B_, Ad, Bd = ser(sols[0]), ser(sols[1]), ser(sols[0], 1), ser(sols[1], 1)
    prods = {'AA': A * A, 'AB': A * B_, 'BB': B_ * B_, 'AAd': A * Ad, 'ABd': A * Bd, 'AdB': Ad * B_, 'BBd': B_ * Bd}
    # radius in rel units: ord of the coefficients' norm at the end, slope -> rel
    ordtu = Fr(-int(pari.valuation(c, l)), 2)
    rad = {}
    for k, P in list(prods.items()) + [('A', A)]:
        e = pari.lift(pari.polcoef(P, N - 2, 'x')); nm = pari.norm(pari(f'Mod({e},{md})'))
        rad[k] = float(-Fr(int(pari.valuation(nm, l)), 2 * (N - 2)) - ordtu)
    print('radius (rel) of the series at u:', rad, flush=True)
    coefs = {k: [pari.lift(pari.polcoef(P, n, 'x')) for n in range(N)] for k, P in prods.items()}
    LU = json.load(open(os.path.join(F.OUT, f'local_terms_{fam}.json')))['poles'][fam]['lambda_u = l0 + l1 t_u']
    data = json.load(open(os.path.join(F.ROOT, 'data', 'anomalous', 'fit_cm.json')))
    out = {'radius_rel_products': rad, 'R': str(R), 'series': []}
    for rec in data:
        if rec.get('fam', '').split()[0] != fam: continue
        st = rec['status'].split('/')
        if st[0] != st[1]: continue
        z = Fr(rec['z']); Bc = rec['B']; num, den = z.numerator, z.denominator
        target = Fr(rec['coef'].get(f'q{l}', '0'))
        pol = pari(f'{den}*t*(1-({a})*t+({c})*t^2)-({num})*(1-({c})*t^2)^2')
        srec = {'z': str(z), 'B': Bc, 'ord_2 W_z': str(target), 'points': []}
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
                ent = {'D_tau': Dt, 'deg_h': k, 'poles': {}}
                cl = pari(0)
                for sg in (1, -1):
                    tu = sg / rootc; sv = T - tu
                    rel = Fr(int(pari.valuation(pari.norm(sv / tu), l)), k); pe = {'rel': str(rel)}
                    ev = {}
                    for key, cf in coefs.items():
                        tot = pari(0); sp_ = pari(1)
                        for n in range(N):
                            e = cf[n]
                            tot += (pari.polcoef(e, 0, 'v') + pari.polcoef(e, 1, 'v') * tu) * sp_; sp_ *= sv
                        ev[key] = tot
                    # M_tau = [[A, A'-lam A],[B, B'-lam B]];  M D M^-1 = (1/det)[[ad+bc, -2ab],[2cd, -(ad+bc)]]
                    adbc = ev['ABd'] + ev['AdB'] - 2 * lam_t * ev['AB']
                    ab = ev['AAd'] - lam_t * ev['AA']; cd = ev['BBd'] - lam_t * ev['BB']
                    det = ev['ABd'] - ev['AdB']
                    Jt = pari.matrix(2, 2, [adbc / det, -2 * ab / det, 2 * cd / det, -adbc / det])
                    lu = pari(LU[0]) + pari(LU[1]) * tu; Dg = pari('[1,0;0,-1]')
                    Mu = pari.matrix(2, 2, [1, -lu, 0, 1])
                    tr = pari.trace(Mu * Dg * Mu ** -1 * Jt)
                    ru = pari.subst(Np, 't', tu) / (tu * (2 - a * tu))
                    X = -(pari(Bc) * pari(f'{num}/{den}') / (2 * sval)) * ru * tr
                    Xl = pari.lift(X); x0 = pari.polcoef(Xl, 0, 'y')
                    hi = min([10 ** 6] + [int(pari.valuation(pari.polcoef(Xl, j, 'y'), l)) for j in range(1, k) if pari.polcoef(Xl, j, 'y') != 0])
                    pe['X_u'] = str(Fr(str(pari.bestappr(x0 + pari(f'O({l}^30)'))))); pe['irrational_part_ord'] = hi
                    if rel > R:
                        w = rel - R; pe['weight'] = str(w)
                        cl += pari(f'{w.numerator}/{w.denominator}') * pari(pe['X_u'])
                    ent['poles']['+' if sg == 1 else '-'] = pe
                ent['c_2'] = str(Fr(str(cl))); ent['match'] = Fr(str(cl)) == target
                srec['points'].append(ent)
                print(z, ent, 'target', target, flush=True)
        out['series'].append(srec)
    with open(os.path.join(F.OUT, 'l8_wild_disc.json'), 'w') as fh: json.dump(out, fh, indent=1, default=str)


if __name__ == '__main__':
    run()
