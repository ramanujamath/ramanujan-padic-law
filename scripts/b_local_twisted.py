"""Twisted (B) for the five (10,3,9) series with quadratic W_z (What remains, item (iii)).

For these series E_z is an extension of Q_p by Q_p(1) (x) chi_m, F = Q(sqrt m) real quadratic (lem:tatechar).
Prediction (prop:Btwist in notes/proof_sketch/anomalous_series_draft.tex): at a prime l | 6 den(z)
  * l inert or ramified in F:  H^1(Q_l, Q_p(1) chi_m) = 0, so the local term vanishes;
  * l split in F:  c_l * sqrt(m) = (v_lam(beta) - v_lam'(beta)) / 2,  beta = W_z^{r_z},
    where sqrt(m) is read in the completion of Q(t_tau) at the place used, and lam is the prime of F below that place.
The local term c_l is the signed formula of prop:Bl23,
  c_l = -(6 B z / s(tau)) * sum_u sigma_u w_l(tau,u) tr(J_u J_tau),
with w = ord_l(t_tau - t_u) in the residue disc of a pole (l >= 5) and the Green weight of lem:annulusN at l = 2
(the trace is branch-independent there).  At l = 3 the weight is the collision term on the branch rho == 1.
Global part: the minus part of W_z, its support and the unit exponent, exactly in F (PARI bnfinit).
At ramified l >= 5 (5, 11, 59) the points lie in a pole disc with weight 1/2 and the term is computed too: it is 0.
lambda_tau is recognised in Q(t_tau) by lindep at 310 digits and then checked to equal lem:lamexact(ii) exactly.
unit_divisibility(): at the primes of data/anomalous/g1z/g1z_K1.json, v_p(b_p(eps)), for the (Mot) argument.
Usage: python3 b_local_twisted.py  -> data/anomalous/b_local/b_local_twisted.json  (needs mpmath, sympy, cypari2)
"""
import json, os, sys, importlib.util
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('bl23', os.path.join(HERE, 'b_local_2_3.py'))
bl23 = importlib.util.module_from_spec(spec); spec.loader.exec_module(bl23)
bl, mp, pari = bl23.bl, bl23.mp, bl23.pari
OUT = os.path.join(HERE, '..', 'data', 'anomalous', 'b_local')
# (z, B, m, W in x = sqrt m, r_z) as in scripts/g1z_padic_check.py QUAD
QUAD = [('-1/45', 7, 5, '(-1+x)/2', F(-4, 3)), ('1/900', 7, 6, 'x-16', F(1, 8)), ('1/10404', 65, 2, '71-8*x', F(1, 24)),
        ('-1/396', 40, 33, '561+161*x', F(1)),
        ('-1/1123596', 36040, 177, '-(25828210572268910247+3411353848357787681*x)', F(1, 3))]
PREC = bl23.PREC
AB = {'-1/45': (2, 7), '1/900': (1, 7), '1/10404': (7, 65), '-1/396': (7, 40), '-1/1123596': (2587, 36040)}  # (A, B) from anomalous_catalogue


def global_part():
    """support of the minus part of W_z and the exponent of the fundamental unit (exact, in F)"""
    out = []
    for zs, B, m, W, r in QUAD:
        z = F(zs)
        pari(f'bnf=bnfinit(x^2-{m},1); Wn=Mod({W},x^2-{m}); eps=Mod(bnf.fu[1],x^2-{m}); be=Wn/subst(lift(Wn),x,-x);')
        S = [int(q) for q in pari(f'factor(6*{z.denominator})[,1]~')]
        rec = {'z': zs, 'm': m, 'h': int(pari('bnf.no')), 'eps': str(pari('lift(eps)')), 'N(eps)': int(pari('norm(eps)')),
               'primes_of_W': {}, 'split_in_6den': [], 'r_z': str(r)}
        # every prime at which W or W/W' has nonzero valuation
        for q in [int(a) for a in pari('factor(numerator(norm(Wn))*denominator(norm(Wn)))[,1]~') if int(a) > 1]:
            dec = pari(f'idealprimedec(bnf,{q})'); n = len(dec)
            typ = 'split' if n == 2 else ('ramified' if int(pari(f'idealprimedec(bnf,{q})[1].e')) == 2 else 'inert')
            vW = [int(pari(f'idealval(bnf,lift(Wn),idealprimedec(bnf,{q})[{j+1}])')) for j in range(n)]
            vb = [int(pari(f'idealval(bnf,lift(be),idealprimedec(bnf,{q})[{j+1}])')) for j in range(n)]
            rec['primes_of_W'][q] = {'type': typ, 'in_6den': q in S, 'v(W)': vW, 'v(W/W\')': vb}
        logrest = pari(f'log(abs(subst(lift(be),x,sqrt({m}))))')
        for q in S:
            if len(pari(f'idealprimedec(bnf,{q})')) != 2: continue
            gam = pari(f'nfbasistoalg(bnf,bnfisprincipal(bnf,idealprimedec(bnf,{q})[1])[2])')
            d = int(pari(f'idealval(bnf,lift(be),idealprimedec(bnf,{q})[1])'))
            logrest -= d * pari(f'my(g={gam}); log(abs(subst(lift(g/subst(lift(g),x,-x)),x,sqrt({m}))))')
            rec['split_in_6den'].append({'l': q, 'gamma(P1)': str(pari(f'lift({gam})')), 'v_P1(W/W\')': d})
        u = logrest / (2 * pari(f'log(abs(subst(lift(eps),x,sqrt({m}))))'))
        uq = F(str(pari(f'bestappr({u},10^4)'))); assert abs(u - pari(f'{uq.numerator}/{uq.denominator}')) < 1e-30
        # W/W' = +- eps^(2u) prod gamma_l/gamma_l'^(v_P1(W/W')); for beta = W^r the exponent is r*u
        rec['unit_exponent_u (W/W\' = eps^2u * ...)'] = str(uq); rec['r_z*u'] = str(r * uq)
        out.append(rec); print('global', zs, rec['split_in_6den'], 'u =', uq, flush=True)
    return out


def sqrt_m_in(fpol, m):
    """g(t) in Q[t] with g^2 = m modulo the (irreducible) polynomial fpol(t), or None"""
    g = pari(f'my(f={fpol},n=poldegree(f,t),a=pollead(f,t),T=a^(n-1)*subst(f,t,y/a),rt=nfroots(T,x^2-{m})); '
             f'if(#rt,subst(lift(rt[1]),y,a*t),0)')
    if g == 0: return None
    assert pari(f'Mod(({g})^2-{m},({fpol})/pollead({fpol}))') == 0
    return g


def lambda_for(zs):
    z = F(zs); pol = pari(f'{z.denominator}*t*(1-t)*(1-9*t)-({z.numerator})*(1-9*t^2)^2'); res = []
    for Fp in pari.factor(pol)[0]:
        deg = int(pari.poldegree(Fp)); co = [int(pari.polcoef(Fp, k)) for k in range(deg, -1, -1)]
        r = sorted(mp.polyroots(co, maxsteps=800, extraprec=1000), key=abs)[0]
        tau = bl23.robust_solve(r); r = bl.tfun(tau); lt = bl.lam_at(tau); D = bl.disc_of(tau)
        vec = [lt] + [r ** k for k in range(deg)]
        sv = '[' + ','.join(f'({mp.nstr(mp.re(v), 310)})+I*({mp.nstr(mp.im(v), 310)})' for v in vec) + ']'
        dep = [int(x) for x in pari(f'lindep({sv})')]
        R = [F(-dep[k + 1], dep[0]) for k in range(deg)]
        err = abs(sum(mp.mpf(c.numerator) / c.denominator * r ** k for k, c in enumerate(R)) - lt)
        assert err < mp.mpf(10) ** -290, err
        # lem:lamexact(ii): lambda_tau = -(A/B) x'(t)/(2z) + 9t/(1-9t^2) on Z_z, exactly in Q[t]/(F_z)
        A, B = AB[zs]
        ex = pari(f'my(x=t*(1-t)*(1-9*t)/(1-9*t^2)^2, T=({Fp})/pollead({Fp})); '
                  f'lift(Mod(-({A})/({B})*deriv(x,t)/(2*({z.numerator}/{z.denominator}))+9*t/(1-9*t^2), T))')
        exact = [F(str(pari.polcoef(ex, k, 't'))) for k in range(deg)]
        assert exact == R, (zs, exact, R)
        res.append({'F': str(Fp), 'D': D, 'lam': [str(c) for c in R], 'equals_lem_lamexact': True})
    return res


def as_rational(el, hm, l, drop=4):
    """an element of Q_l[y]/hm that is a rational number: return it (found with the last `drop` digits discarded,
    which carry the truncation error of the transport) and the valuation of its other coordinates"""
    L = pari.lift(el); k = int(pari.poldegree(hm))
    hi = min([10 ** 6] + [int(pari.valuation(pari.polcoef(L, j, 'y'), l)) for j in range(1, k) if pari.polcoef(L, j, 'y') != 0])
    c0 = pari.polcoef(L, 0, 'y'); pr = int(pari.padicprec(c0, l))
    return F(str(pari.bestappr(c0 + pari(f'O({l}^{pr - drop})')))), hi


def valF(a_minus_b_root, l, hm):
    k = int(pari.poldegree(hm)); return F(int(pari.valuation(pari.norm(a_minus_b_root), l)), k)


def local_solutions_at(TU, N):
    """bl.local_solutions with the centre TU in place of -1/3 (phi_A = 1 + O(s), phi_B = s + O(s^2), s = t - TU)"""
    old = bl.TU; bl.TU = TU
    try: return bl.local_solutions(N)
    finally: bl.TU = old


def local_part(lam):
    out = []
    sols_disc = {'u0': local_solutions_at(F(-1, 3), 260), 'u1': local_solutions_at(F(1, 3), 260)}
    ann = {l: bl23.laurent(l, int(PREC * 1.6) + 20) for l in (2, 3)}
    for zs, B, m, W, r in QUAD:
        z = F(zs); zp = pari(f'{z.numerator}/{z.denominator}')
        Sl = [int(q) for q in pari(f'factor(6*{z.denominator})[,1]~')]
        for fac in lam[zs]:
            Fp = pari(fac['F']); D = fac['D']; Rl = [pari(x) for x in fac['lam']]
            g = sqrt_m_in(Fp, m)
            for l in Sl:
                typ = {1: 'split', -1: 'inert', 0: 'ramified'}[int(pari(f'kronecker({m if m % 4 == 1 else 4 * m},{l})'))]
                for h in pari.factorpadic(Fp, l, 36 if l >= 5 else PREC + 40)[0]:
                    k = int(pari.poldegree(h)); hm = pari(f'subst(({h})/pollead({h}),t,y)'); root = pari(f'Mod(y,{hm})')
                    lt = sum(c * root ** i for i, c in enumerate(Rl))
                    signed = pari(0); detail = {}
                    if l >= 5:
                        # residue discs of the two poles u0 = -1/3 (D = -3) and u1 = +1/3 (D = -12)
                        for nm, tu0, lu0 in (('u0', '-1/3', '3/2'), ('u1', '1/3', '-3/2')):
                            vv = int(pari.valuation(pari.norm(root - pari(tu0)), l))
                            if vv <= 0: continue
                            w = F(vv, k); s = root - pari(tu0); sd = sols_disc[nm]
                            A = B_ = Ad = Bd = pari(0); sp_ = pari(1)
                            for n in range(259):
                                A += pari(str(sd[0][n])) * sp_; B_ += pari(str(sd[1][n])) * sp_
                                Ad += pari(str(sd[0][n + 1] * (n + 1))) * sp_; Bd += pari(str(sd[1][n + 1] * (n + 1))) * sp_
                                sp_ *= s
                            Mu = pari(f'[1,-({lu0});0,1]'); Mt = pari.matrix(2, 2, [A, Ad - lt * A, B_, Bd - lt * B_])
                            tr = pari.trace(Mu * bl23.S * Mu ** -1 * Mt * bl23.S * Mt ** -1)
                            signed = signed + bl23.SIGMA[nm] * pari(f'{w.numerator}/{w.denominator}') * tr
                            detail[nm] = {'weight': str(w)}
                    else:
                        sols = ann[l]; XP = bl23.Xof(l, root); pos = F(int(pari.valuation(pari.norm(XP), l)), k)
                        if 0 < pos < bl23.SETUP[l][3]:
                            Nt = bl23.Nmat(l, sols, XP, lt)
                            for nm, (tu, lu, Du) in bl23.POLES.items():
                                XU = bl23.Xof(l, bl23.padic(tu, l)); Nu = bl23.Nmat(l, sols, XU, bl23.padic(lu, l))
                                pu = F(bl23.v(F(tu) - 1, l)) if l == 2 else F(-bl23.v(tu, l))
                                dist = F(int(pari.valuation(pari.norm(XP - XU), l)), k)
                                wgt = bl23.green(l, pos, pu) if l == 2 else max(F(0), dist - pu)
                                Ju = Nu * bl23.S * Nu ** -1; Jt = Nt * bl23.S * Nt ** -1
                                aa = Ju[0, 0] * Jt[0, 0] + Ju[1, 1] * Jt[1, 1]; bb = Ju[0, 1] * Jt[1, 0]; dd = Ju[1, 0] * Jt[0, 1]
                                if wgt != 0:
                                    trb = aa if l == 2 else bb * bl23.sqrt1(XP / XU, 4 * PREC) + dd / bl23.sqrt1(XP / XU, 4 * PREC)
                                    signed = signed + bl23.SIGMA[nm] * pari(f'{wgt.numerator}/{wgt.denominator}') * trb
                                detail[nm] = {'pos_u': str(pu), 'weight': str(wgt)}
                            detail['ord_X'] = str(pos)
                        else:
                            detail['ord_X'] = str(pos) + ' (off the annulus)'
                    cl = -6 * B * zp * signed / bl23.s_of_t(root)
                    rec = {'z': zs, 'm': m, 'l': l, 'type_in_F': typ, 'place_deg': k, 'D_tau': D, 'detail': detail}
                    if signed == 0:
                        rec['c_l'] = '0'; rec['c_l*sqrt(m)'] = '0'
                        if detail and any(isinstance(d, dict) and d.get('weight', '0') != '0' for d in detail.values()):
                            Ls = pari.lift(signed)   # cancellation between the two poles: record the precision of the zero
                            rec['zero_to_l^'] = min(int(pari.valuation(pari.polcoef(Ls, j, 'y'), l)) for j in range(k))
                    else:
                        sq = pari.subst(g, 't', root)                       # the global sqrt(m) at this place
                        val, hi = as_rational(cl * sq, hm, l)
                        rec['c_l*sqrt(m)'] = str(val); rec['other_coords_val'] = min(hi, 10 ** 6)
                        c2, hi2 = as_rational(cl * cl, hm, l); rec['c_l^2'] = str(c2)
                    # prediction from W: lam = prime of F with sqrt m |-> g(root)
                    if typ == 'split':
                        sq = pari.subst(g, 't', root)
                        a, b = pari(f'polcoef({W},0,x)'), pari(f'polcoef({W},1,x)')
                        vl = valF(a + b * sq, l, hm); vl2 = valF(a - b * sq, l, hm)
                        rec['pred=(v_lam-v_lam\')(beta)/2'] = str(r * (vl - vl2) / 2)
                        rec['match'] = rec['c_l*sqrt(m)'] == rec['pred=(v_lam-v_lam\')(beta)/2']
                    else:
                        rec['pred'] = '0 (H^1 = 0)'; rec['match'] = rec['c_l*sqrt(m)'] == '0'
                    out.append(rec)
                    print(zs, 'l =', l, typ, 'deg', k, detail, rec.get('zero_to_l^', ''), 'c_l*sqrt m =', rec['c_l*sqrt(m)'],
                          'pred', rec.get('pred=(v_lam-v_lam\')(beta)/2', rec.get('pred')), rec['match'], flush=True)
    return out


def unit_divisibility():
    """Under (Mot), kappa L = r_z b_p(W_z) + y b_p(eps) with y rational and independent of p.
    At each ordinary p where kappa L = r_z b_p(W_z) mod p^2 was checked (data/anomalous/g1z/g1z_K1.json),
    v_p(y) >= 2 - v_p(b_p(eps)).  Record v_p(b_p(eps)) and the size of the product of the primes with v_p = 1."""
    import math
    fn = os.path.join(os.path.dirname(OUT), 'g1z', 'g1z_K1.json')
    d = json.load(open(fn))
    EPS = {'-1/45': (5, '(1-x)/2'), '1/900': (6, '5-2*x'), '1/10404': (2, '1+x'),
           '-1/396': (33, '23-4*x'), '-1/1123596': (177, '62423-4692*x')}
    res = {}
    for zs, (m, e) in EPS.items():
        ps = sorted(int(p) for p, v in d.items()
                    if isinstance(v['series'].get(zs), dict) and v['series'][zs]['agree_mod_p_pow'] >= 2)
        good, other = [], []
        for p in ps:
            u = pari(f'lift(lift(Mod(Mod(1,{p}^3)*({e}), x^2-{m})^({p}^2-1)))')
            a1 = pari(f'polcoef({u},1,x)')
            v = 3 if int(a1) == 0 else int(pari(f'valuation({a1},{p})'))   # = v_p(b_p(eps)), capped at 3
            (good if v == 1 else other).append(p if v == 1 else [p, v])
        res[zs] = {'primes_checked_mod_p2': len(ps), 'v_p(b_p(eps))=1': len(good), 'other': other,
                   'log10_prod_primes_dividing_num_y': round(sum(math.log10(p) for p in good), 1)}
        print(zs, res[zs], flush=True)
    return res


def main():
    res = {'global': global_part()}
    res['lambda'] = {zs: lambda_for(zs) for zs, *_ in QUAD}
    res['local'] = local_part(res['lambda'])
    res['unit_divisibility'] = unit_divisibility()
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'b_local_twisted.json'), 'w') as fh: json.dump(res, fh, indent=1, default=str)
    print('all match:', all(r['match'] for r in res['local']))


if __name__ == '__main__':
    main()
