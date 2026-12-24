"""Copy of scripts/p3_local_gz.py for the class-number-four series (sec/cycles.tex, after cor:P3threeD), with one change:
the rational recognition of the coefficients of R in exact_data uses bestappr with denominators up to 10^(0.4 PREC) and
accepts only an approximation good to 10^(-0.85 PREC) (instead of 10^(PREC/4) and 10^(-PREC/2)), so that the working
precision can be about 2.5 times the height of R instead of 4 times.  Everything else is unchanged.

Round 2 of the conj:P3 thread: the local terms (B_{z,p}) at the Gross-Zagier primes l >= 5 of the conductor-p
translates, by the method of Proposition prop:Bl23 (sec/ordinary.tex) applied to the marked points T_p(tau_z)^{(p)}.

For a series z of (10,3,9), an ordinary prime p and a prime l >= 5 at which a conductor-p translate zeta of tau_z
meets a pole u in {u_0 (t=-1/3), u_1 (t=1/3)} l-adically, the predicted contribution of zeta to ord_l Y_{z,p} is
    c_l(zeta) = -(6Bz/s(tau_z)) * sigma_u * m_l(zeta) * tr(J_u J_zeta),       m_l = ord_l(t(zeta) - t(u)),
with s the rational function sqrt(P(x(t))) of lem:ALfrob, s ~ 12 sigma_u x near u, and J_P = alpha_P/sqrt(D_P)
transported l-adically through the residue disc of u (local solutions of the Picard-Fuchs equation at t(u)).
The sign conventions are calibrated on the conductor-one case of prop:Bl511 (z = 1/100, l = 5, c_5 = -1).

Exact algebraic input (recognized at the real place and checked):
  * t(tau_z) is a root of a factor min_b of the quartic x(t) = z;
  * Psi(T) = prod_{zeta in T_p(tau_z)^{(p)}} (T - t(zeta)) has coefficients in Q(t(tau_z));
  * lambda_zeta = (x'(t)/(2x)) R(x(t)) + 9t/(1-9t^2) with R in Q[X] of degree <= p-2 (lem:lamexact(i): e = R(x)
    on the conductor-p points, e being Atkin-Lehner invariant).
Then everything is evaluated in Q_l[y]/(g(y)) for the l-adic factors g of Psi, and summed (traces).
Usage: python3 p3_local_gz.py z p l1 [l2 ...]          e.g. python3 p3_local_gz.py 1/54 7 5 11
       python3 p3_local_gz.py --pair z p                every l in S_{z,p} for the four pairs of PAIRS, with data file
At l = 2, 3 the weights are those of lem:annulusN (Green weight G_3 at 2, collision weight i_3 at 3).
"""
import sys, os, json
from fractions import Fraction
from math import comb
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4 * 10**9)
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # scripts/
sys.path.insert(0, HERE)
import anomalous_catalogue as AC

def setup(prec):
    pari.set_real_precision(prec)
    pari('tf(tt)=eta(tt,1)^4*eta(6*tt,1)^8/(eta(2*tt,1)^8*eta(3*tt,1)^4)')
    pari('f0f(tt)=eta(2*tt,1)^6*eta(3*tt,1)/(eta(tt,1)^3*eta(6*tt,1)^2)')
    pari('xr(t)=t*(1-10*t+9*t^2)/(1-9*t^2)^2')
    pari('xf(tt)=xr(tf(tt))')
    pari('lamf(tt)=my(dt=derivnum(u=tt,tf(u)),df=derivnum(u=tt,f0f(u))); (df/dt)/f0f(tt)+(1/dt)/(2*I*imag(tt))')
    # s(t) = sqrt(P(x(t))) as a rational function of t
    pari('Pt=1-40*xr(t)+144*xr(t)^2; st=(()->my(N=numerator(Pt),D=denominator(Pt),n1,d1); if(!issquare(N,&n1)||!issquare(D,&d1),error("P(x(t)) not a square")); n1/d1)()')

def tau_of(z):
    pari('XT=(()->my(L=400,Eq(d)=subst(eta(q+O(q^(ceil(L/d)+1))),q,q^d)+O(q^L),tq); tq=q*Eq(1)^4*Eq(6)^8/(Eq(2)^8*Eq(3)^4); subst(truncate(tq*(1-10*tq+9*tq^2)/(1-9*tq^2)^2),q,X))()')
    pari(f'zz={z}; qz=(()->my(q=1.*zz); for(it=1,400, q=q-(subst(XT,X,q)-zz)/subst(deriv(XT),X,q)); q)();'
         'T=log(qz+0.*I)/(2*Pi*I); if(imag(T)<0,T=conj(T))')
    pari(f'for(i=1,30, my(d=derivnum(u=T,xf(u))); T=T-(xf(T)-({z}))/d)')

def local_solutions(tu, N):
    PF = ([Fraction(0), Fraction(1), Fraction(-10), Fraction(9)], [Fraction(1), Fraction(-20), Fraction(27)], [Fraction(-3), Fraction(9)])
    def shift(p):
        out = [Fraction(0)] * len(p)
        for k, a in enumerate(p):
            for j in range(k + 1): out[j] += a * comb(k, j) * tu ** (k - j)
        return out
    p2, p1, p0 = (shift(p) for p in PF)
    sols = []
    for init in [(Fraction(1), Fraction(0)), (Fraction(0), Fraction(1))]:
        a = [init[0], init[1]] + [Fraction(0)] * N
        for n in range(N):
            tot = sum(c * (n - k + 2) * (n - k + 1) * a[n - k + 2] for k, c in enumerate(p2) if k > 0 and n - k + 2 >= 0)
            tot += sum(c * (n - k + 1) * a[n - k + 1] for k, c in enumerate(p1) if n - k + 1 >= 0)
            tot += sum(c * a[n - k] for k, c in enumerate(p0) if n - k >= 0)
            a[n + 2] = -tot / (p2[0] * (n + 2) * (n + 1))
        sols.append(a[:N])
    return sols

POLES = {'u0': (Fraction(-1, 3), '3/2'), 'u1': (Fraction(1, 3), '-3/2')}

def exact_data(z, p, prec):
    setup(prec); tau_of(z)
    # factor of the quartic through t(tau_z)
    pari(f'zz={z}; Q4=denominator(zz)*t*(1-10*t+9*t^2)-numerator(zz)*(1-9*t^2)^2; tb=tf(T)')
    facs = pari('factor(Q4)[,1]')
    mb = None
    for fa in facs:
        if abs(complex(pari(f'subst({fa},t,tb)'))) < 1e-50: mb = fa
    assert mb is not None
    pari(f'mb={mb}; d=poldegree(mb)')
    d = int(pari('d'))
    pari('TS=List(); XS=List(); ES=List()')
    for j in [None] + list(range(p)):
        expr = f'{p}*T' if j is None else f'(T+{j})/{p}'
        pari(f'wp={expr}; tw=tf(wp); xw=xr(tw)')
        if abs(complex(pari('xw-zz'))) < 1e-40: continue
        pari('lw=lamf(wp); ew=(lw-9*tw/(1-9*tw^2))*2*xw/subst(deriv(xr(t)),t,tw)')
        pari('listput(TS,tw); listput(XS,xw); listput(ES,ew)')
    assert int(pari('#TS')) == p - 1
    # R(X): interpolation of e on the x-values
    pari('Rc=polinterpolate(Vec(XS),Vec(ES),X)')
    R = []
    for k in range(p - 1):
        c = pari(f'polcoef(Rc,{k},X)')
        assert int(pari(f'abs(imag({c}))<10^(-{prec}\\3)')), ('R imag', k)
        r = pari(f'bestappr(real({c}),10^((4*{prec})\\10))')
        assert int(pari(f'abs({r}-real({c}))<10^(-(85*{prec})\\100)*max(1,abs({c}))')), ('R rec', k)
        R.append(str(r))
    # Psi(T) with coefficients in Q(tb)
    pari('Psi=prod(k=1,#TS,Y-TS[k])')
    Psi = []
    for k in range(p):
        pari(f'ck=polcoef(Psi,{k},Y)')
        vec = '[ck,' + ','.join(f'tb^{i}' for i in range(d)) + ']'
        rel = [int(a) for a in pari(f'lindep({vec})')]
        assert rel[0] != 0
        co = [str(Fraction(-rel[i + 1], rel[0])) for i in range(d)]
        val = pari('+'.join(f'({c})*tb^{i}' for i, c in enumerate(co)))
        assert int(pari(f'abs({val}-ck)<10^(-{prec}\\2)*max(1,abs(ck))')), ('Psi rec', k)
        Psi.append(co)
    sb = complex(pari('subst(st,t,tb)'))
    return {'z': z, 'p': p, 'min_b': str(mb), 'tb': str(pari('tb'))[:40], 'R': R, 'Psi': Psi,
            's_at_tb_numeric': [sb.real, sb.imag]}

def rat(x, l, K):
    """rational reconstruction of an l-adic number known modulo l^K"""
    v = int(pari.valuation(x, l)) if x != 0 else 0
    if x == 0: return pari(0)
    u = pari(f'lift(({x})/{l}^({v})+O({l}^{K}))')
    return pari(f'bestappr(Mod({u},{l}^{K}))') * pari(l) ** v

def local_terms(ex, l, prec=60, N=400):
    """Sum of c_l(zeta) over the zeta in T_p(tau_z)^{(p)} that meet a pole l-adically, for every l-adic embedding
    of the base point (one value per Q_l-conjugacy class of embeddings; all must agree)."""
    z = Fraction(ex['z']); p = ex['p']
    B = [s for s in AC.SERIES if s[0] == '(10,3,9)' and s[1] == z][0][3]
    Rpol = '+'.join(f'({c})*X^{k}' for k, c in enumerate(ex['R']))
    Psi = '+'.join('(' + '+'.join(f'({c})*t^{i}' for i, c in enumerate(co)) + f')*Y^{k}' for k, co in enumerate(ex['Psi']))
    pari(f'Rp={Rpol}; mb={ex["min_b"]}; PsiT={Psi}; NT=polresultant(mb,PsiT,t)')
    # the base point as a function of the translate: t_b = r(w) on Q[w]/N(w), from gcd(mb(t), Psi(w,t))
    pari('NW=subst(NT,Y,w); G=gcd(mb*Mod(1,NW), subst(PsiT,Y,Mod(w,NW))); rb=-polcoef(G,0,t)/polcoef(G,1,t)')
    assert int(pari('poldegree(G,t)')) == 1
    sols = {u: local_solutions(tu, N) for u, (tu, _) in POLES.items()}
    sigma = {}
    for u, (tu, _) in POLES.items():
        lim = pari(f'subst(st/xr(t),t,{tu})')      # s ~ 12 sigma_u x near u
        assert abs(abs(float(lim)) - 12) < 1e-30, lim
        sigma[u] = 1 if float(lim) > 0 else -1
    total = pari(0); details = []
    for g in pari(f'factorpadic(NT,{l},{prec})[,1]'):
        k = int(pari.poldegree(g)); gy = pari(f'subst(({g})/pollead({g}),Y,y)'); root = pari(f'Mod(y,{gy})')
        for u, (tu, lu) in POLES.items():
            v = int(pari(f'valuation(norm({root}-({tu})),{l})'))
            if v <= 0: continue
            m = Fraction(v, k)
            sv = root - pari(str(tu)); A = Bv = Ad = Bd = pari(0); sp = pari(1); S0, S1 = sols[u]
            for n in range(N - 1):
                A += pari(str(S0[n])) * sp; Bv += pari(str(S1[n])) * sp
                Ad += pari(str(S0[n + 1] * (n + 1))) * sp; Bd += pari(str(S1[n + 1] * (n + 1))) * sp
                sp *= sv
            xT = pari(f'subst(xr(t),t,{root})'); xpT = pari(f'subst(deriv(xr(t)),t,{root})')
            lam_t = xpT / (2 * xT) * pari(f'subst(Rp,X,{xT})') + 9 * root / (1 - 9 * root ** 2)
            Dg = pari('[1,0;0,-1]'); Mu = pari(f'[1,-({lu});0,1]')
            Mt = pari.matrix(2, 2, [A, Ad - lam_t * A, Bv, Bd - lam_t * Bv])
            trJJ = pari.trace(Mu * Dg * Mu ** -1 * Mt * Dg * Mt ** -1)
            tb = pari(f'subst(lift(rb),w,{root})'); sb = pari(f'subst(st,t,{tb})')
            # s(t_b) = +-sqrt(P(z)) exactly (t_b lies over x = z); recover full precision by Newton's iteration
            Pz = pari(str(1 - 40 * z + 144 * z * z))
            sb = pari(f'Mod(lift(lift({sb})),{gy})')       # drop the precision bookkeeping, keep the residue
            for _ in range(12): sb = (sb + Pz / sb) / 2
            c = -6 * pari(str(B)) * pari(str(z)) / sb * sigma[u] * pari(str(m)) * trJJ
            ct = pari.trace(c)
            # D_u D_zeta tr^2 = s^2 with s = Trd(alpha_u alpha_zeta) an integer
            tr2 = rat(pari(f'trace({trJJ}^2)/{k}'), l, prec // 2)
            total += ct
            details.append({'pole': u, 'deg': k, 'm': str(m), 'tr^2': str(tr2),
                            'sum_c': str(rat(ct, l, prec // 2))})
    nb = int(pari('poldegree(mb)'))
    tot = str(rat(total / nb, l, prec // 2))       # average over the nb embeddings of the base point
    return details, sigma, tot

def local_terms_23(ex, l, prec=800, Nlaur=200):
    """The same sum at l = 2, 3, with the weights of Lemma lem:annulusN (supersingular annulus), reusing
    scripts/b_local_2_3.py: Green weight G_3 on the annulus at 2 (trace branch independent), collision weight
    i_3 on the branch P^(0) at 3; points off the annulus contribute 0."""
    import importlib.util
    spec = importlib.util.spec_from_file_location('b23', os.path.join(HERE, 'b_local_2_3.py'))
    b23 = importlib.util.module_from_spec(spec); spec.loader.exec_module(b23)
    pq = b23.pari                                   # b_local_2_3 has its own PARI instance
    # the conductor-p translates generate fields with large discriminant at l (e.g. v_2(disc) = 368 for 1/54 at 7),
    # so the arithmetic in Q_l[y]/(g) needs a much higher working precision than for the points of Z_z
    b23.PREC = prec - 60
    z = Fraction(ex['z']); B = [s for s in AC.SERIES if s[0] == '(10,3,9)' and s[1] == z][0][3]
    Rpol = '+'.join(f'({c})*X^{k}' for k, c in enumerate(ex['R']))
    Psi = '+'.join('(' + '+'.join(f'({c})*t^{i}' for i, c in enumerate(co)) + f')*Y^{k}' for k, co in enumerate(ex['Psi']))
    pq(f'Rp={Rpol}; mb={ex["min_b"]}; PsiT={Psi}; NT=polresultant(mb,PsiT,t)')
    pq('NW=subst(NT,Y,w); G=gcd(mb*Mod(1,NW), subst(PsiT,Y,Mod(w,NW))); rb=-polcoef(G,0,t)/polcoef(G,1,t)')
    pq('xr(t)=t*(1-10*t+9*t^2)/(1-9*t^2)^2')
    sols = b23.laurent(l, Nlaur)
    Np = {}
    for nm, (tu, lu, Du) in b23.POLES.items():
        XP = b23.Xof(l, b23.padic(tu, l)); Np[nm] = (b23.Nmat(l, sols, XP, b23.padic(lu, l)), XP)
    width = b23.SETUP[l][3]
    Pz = pq(str(1 - 40 * z + 144 * z * z)); total = pq(0); details = []
    for g in pq(f'factorpadic(NT,{l},{prec})[,1]'):
        k = int(pq.poldegree(g)); gy = pq(f'subst(({g})/pollead({g}),Y,y)'); root = pq(f'Mod(y,{gy})')
        XP = b23.Xof(l, root); pos = Fraction(int(pq.valuation(pq.norm(XP), l)), k)
        if not 0 < pos < width:
            details.append({'deg': k, 'ord_X': str(pos), 'in_annulus': False}); continue
        # an element of Q_l[y]/(g) that lies in a smaller field (e.g. x(zeta) in Q_l when the factor is an
        # Atkin-Lehner orbit) has coordinates 0 + O(l^N) that PARI carries with tiny relative precision; reset
        # every coordinate to a common absolute precision before dividing, or the inverses lose everything
        K = prec - 120
        cl = lambda el: pq(f'Mod(Pol(apply(c->c+O({l}^{K}),Vec(lift({el}))),y),{gy})')
        xT = cl(pq(f'subst(xr(t),t,{root})')); xpT = cl(pq(f'subst(deriv(xr(t)),t,{root})'))
        lam_t = cl(cl(xpT / (2 * xT)) * cl(pq(f'subst(Rp,X,{xT})')) + cl(9 * root / (1 - 9 * root ** 2)))
        Nt = b23.Nmat(l, sols, XP, lam_t)
        signed = pq(0); rec = {'deg': k, 'ord_X': str(pos), 'in_annulus': True}
        for nm, (Nu, Xu) in Np.items():
            pu = Fraction(b23.v(Fraction(b23.POLES[nm][0]) - 1, l)) if l == 2 else Fraction(-b23.v(b23.POLES[nm][0], l))
            dist = Fraction(int(pq.valuation(pq.norm(XP - Xu), l)), k)
            wgt = b23.green(l, pos, pu) if l == 2 else max(Fraction(0), dist - pu)
            rec[nm] = {'pos_u': str(pu), 'weight': str(wgt)}
            if wgt == 0: continue
            Ju = Nu * b23.S * Nu ** -1; Jt = Nt * b23.S * Nt ** -1
            aa = Ju[0, 0] * Jt[0, 0] + Ju[1, 1] * Jt[1, 1]; bb = Ju[0, 1] * Jt[1, 0]; dd = Ju[1, 0] * Jt[0, 1]
            vv = lambda g: 10 ** 6 if g == 0 else int(pq.valuation(pq.norm(g), l)) // k
            rec[nm]['shape_digits'] = min(999, min(vv(bb), vv(dd)) if l == 2 else vv(aa))   # b = d = 0 at 2, a = 0 at 3
            if l == 2: trb = aa
            else:
                c = XP / Xu; r = pq(1) * c ** 0                 # sqrt(X_zeta/X_u) == 1, by Newton's iteration
                for _ in range(40): r = (r + c / r) / 2
                trb = bb * r + dd / r
            signed = signed + b23.SIGMA[nm] * pq(f'{wgt.numerator}/{wgt.denominator}') * trb
        if signed == 0:
            details.append(rec); continue
        tb = cl(pq(f'subst(lift(rb),w,{root})')); sb = b23.s_of_t(tb)
        sb = pq(f'Mod(lift(lift({sb})),{gy})')
        for _ in range(14): sb = (sb + Pz / sb) / 2
        ct = pq.trace(-6 * B * pq(str(z)) * signed / sb)
        total += ct; rec['sum_c'] = str(rat_q(pq, ct, l, 60)); rec['padicprec'] = int(pq.padicprec(ct, l)); details.append(rec)
    nb = int(pq('poldegree(mb)'))
    return details, str(rat_q(pq, total / nb, l, 60))

def rat_q(P, x, l, K):
    """rational reconstruction of an l-adic number from l^K, checked against the reconstruction from l^(3K/2).
    (PARI's precision bookkeeping overstates the accuracy here: the Laurent series on the annulus are truncated,
    so the true accuracy is a few hundred l-adic digits, far below padicprec.)"""
    if x == 0: return P(0)
    v = int(P.valuation(x, l))
    def rec(N):
        u = P(f'lift(({x})/{l}^({v})+O({l}^{N}))')
        return P(f'bestappr(Mod({u},{l}^{N}))') * P(l) ** v
    r1, r2 = rec(K), rec(3 * K // 2)
    assert r1 == r2, ('reconstruction unstable', r1, r2)
    return r1

# the four pairs done in round 2, with p*log Y_{z,p} = sum c_l log l as identified at the real place
# (obs:P3support; data/anomalous/p3_kummer_support.json; 1/54 at 7 from subsec:P3)
PAIRS = {('1/54', 7): {2: 30, 3: 11, 5: 10, 11: -16},
         ('1/54', 13): {2: -12, 3: -64, 5: 80, 11: 14, 17: 9, 23: -40},
         ('-1/12', 13): {2: 24, 3: 0, 11: 40, 23: 44, 107: -40, 251: 32, 311: -28, 443: -16, 491: 8, 503: -4},
         ('1/100', 19): {2: -36, 3: 0, 5: 2, 23: -50, 29: -14, 53: 29, 317: -43, 797: -37, 941: 35, 1637: 23,
                         1877: 17, 1997: -13, 2141: 5}}
OUTDIR = os.path.join(HERE, '..', 'data', 'anomalous', 'p3_local_gz')

def run_pair(z, p, prec5=300, prec23=1500):
    """all l in S_{z,p} (the keys of PAIRS: primes of 6 den(z) and of the denominators of Phi_{z,p}); compares
    the local sum e_l with ord_l Y_{z,p} = c_l/p. Writes data/anomalous/p3_local_gz/<z>_<p>.json."""
    os.makedirs(OUTDIR, exist_ok=True)
    tag = z.replace('/', '_').replace('-', 'm') + f'_{p}'
    exf = os.path.join(OUTDIR, f'exact_{tag}.json')
    if os.path.exists(exf): ex = json.load(open(exf)); setup(100)     # defines xr, st for local_terms
    else:
        ex = exact_data(z, p, 400 if p < 10 else 1500); json.dump(ex, open(exf, 'w'))
    out = {'z': z, 'p': p, 'primes': {}}
    for l, c in sorted(PAIRS[(z, p)].items()):
        if l in (2, 3): det, tot = local_terms_23(ex, l, prec=prec23)
        else: det, _, tot = local_terms(ex, l, prec=prec5)
        tot = Fraction(str(tot)); target = Fraction(c, p)
        out['primes'][l] = {'e_l': str(tot), 'ord_l_Y': str(target), 'match': tot == target, 'details': det}
        print(z, p, l, 'e_l =', tot, ' ord_l Y =', target, tot == target, flush=True)
    out['all_match'] = all(v['match'] for v in out['primes'].values())
    json.dump(out, open(os.path.join(OUTDIR, f'{tag}.json'), 'w'), indent=1, default=str)
    return out

if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == '--pair':
    run_pair(sys.argv[2], int(sys.argv[3])); sys.exit(0)

if __name__ == '__main__':
    z, p = sys.argv[1], int(sys.argv[2]); ls = [int(a) for a in sys.argv[3:]]
    prec = int(os.environ.get('P3PREC', 400 if p < 10 else 1500))
    ex = exact_data(z, p, prec)
    print(json.dumps({k: ex[k] for k in ('z', 'p', 'min_b', 'R')}), flush=True)
    for l in ls:
        if l in (2, 3):
            det, tot = local_terms_23(ex, l); print(json.dumps({'l': l, 'total': tot, 'details': det}), flush=True); continue
        det, sig, tot = local_terms(ex, l)
        print(json.dumps({'l': l, 'total_over_all_embeddings': tot, 'details': det}), flush=True)
