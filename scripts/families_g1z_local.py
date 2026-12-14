"""Step (B) of (G1_z) at good primes for the five other C-families (6A, L5, L8, (17,6,72), L9), with (10,3,9) as control.

For a series z of family (a,b,c), x = t(1-at+ct^2)/(1-ct^2)^2, and a prime l | den(z) at which the residue-disc method of
Proposition prop:Bl511 applies (l not a level prime of the family's curve), every l-adic point tau of Z_z = x^{-1}(z) lies in
the residue disc of a pole u (t_u^2 = 1/c), and the local term of the Tate extension E_z is

    c_l = -(B z / (2 s(tau))) * sum_u r_u * ord_l(t_tau - t_u) * tr(J_u J_tau),                       (*)

with s = N(t)/(1-ct^2)^2 (s^2 = P(x)), r_u = lim_{t->t_u} s/x = N(t_u)/(t_u (2 - a t_u)), and J_P = Pi_{Fil^1} - Pi_{L_2}
the difference of the two CM eigenprojectors at P, transported l-adically along the disc.  For (10,3,9) this is the formula
of Proposition prop:Bl23 (r_u = 12 sigma_u).  Everything is family-free except the PF data and the eta quotient for t.

1. PF.  f0^2 = theta_q t / (t(1-at+ct^2)) and t(1-at+ct^2) f'' + (1-2at+3ct^2) f' + (ct-b) f = 0 (checked on q-expansions).
2. lambda_P (the second eigenline nabla omega - lambda omega in the frame (omega, nabla_{d/dt} omega), omega with periods
   (f0, tau f0)) = (1/2)[theta^2 t/(theta t)^2 - p1/p2] + 1/(2 pi i theta t * 2 i Im tau), computed from t(tau) alone at 320
   digits and recognised in Q(t(P)) by lindep (residual < 1e-290).  This is the one numerical input, as in prop:Bl511.
3. Horizontal transport by the local solutions of PF at t_u (exact, in Q(t_u)), evaluated in Q_l[y]/(h(y)) for each l-adic
   factor h of x - z, as in scripts/b_local_5_11.py.
4. Comparison.  Rational W_z (L8, (17,6,72), L9, (10,3,9)): c_l against the exact fit coefficient q_l = ord_l W_z of
   data/anomalous/fit_cm.json.  Quadratic W_z (6A, L5, F = Q(sqrt m) imaginary): c_l lies in sqrt(m) Q, and c_l/sqrt(m),
   with sqrt(m) in Q_l the root at which the fitted element alpha = (u+v sqrt m)/w of norm l^e is divisible by l, is
   compared with the fitted coefficient of b(alpha).

Usage: python3 scripts/families_g1z_local.py   (cypari2, mpmath; a few minutes)  -> data/anomalous/families/g1z/local_terms.json
"""
import os, json, sys
from fractions import Fraction as Fr
from math import comb
import mpmath as mp
import cypari2

pari = cypari2.Pari(); pari.allocatemem(2 * 10 ** 9); pari.set_real_precision(340)
mp.mp.dps = 320
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, '..')
OUT = os.path.join(ROOT, 'data', 'anomalous', 'families', 'g1z')

# name in fit_cm.json -> (a, b, c), t = sgn * prod eta(d tau)^e_d  (or the L5 product), primes where the curve is bad
FAM = {
    '(10,3,9)': dict(abc=(10, 3, 9), eta={1: 4, 2: -8, 3: -4, 6: 8}, sgn=1, level={2, 3}),
    '6A': dict(abc=(7, 2, -8), eta={1: 3, 2: -3, 3: -9, 6: 9}, sgn=1, level={2, 3}),
    'L5': dict(abc=(11, 3, -1), eta=None, sgn=1, level={5}),
    'L8': dict(abc=(12, 4, 32), eta={1: 4, 2: -10, 4: 2, 8: 4}, sgn=1, level={2}),
    '(17,6,72)': dict(abc=(17, 6, 72), eta={1: -5, 2: 1, 3: -1, 6: 5}, sgn=-1, level={2, 3}),
    'L9': dict(abc=(9, 3, 27), eta={1: -3, 9: 3}, sgn=-1, level={3}),
}


def cn(fam, n):
    f = FAM[fam]
    if f['eta'] is None: return 5 * int(pari.kronecker(n, 5))
    return sum(e for d, e in f['eta'].items() if n % d == 0)


def tdata(fam, tau):
    """t, L1 = theta log t, L2 = theta^2 log t at tau (q-products summed directly)."""
    q = mp.exp(2j * mp.pi * tau); lt = mp.log(FAM[fam]['sgn']) + 2j * mp.pi * tau
    L1 = mp.mpf(1); L2 = mp.mpf(0); qn = q; n = 1; eps = mp.mpf(10) ** (-mp.mp.dps - 10)
    while abs(qn) > eps:
        c = cn(fam, n)
        if c:
            lt += c * mp.log(1 - qn); L1 -= c * n * qn / (1 - qn); L2 -= c * n * n * qn / (1 - qn) ** 2
        qn *= q; n += 1
    return mp.exp(lt), L1, L2


def tfun(fam, tau): return tdata(fam, tau)[0]


def lam_at(fam, tau):
    a, b, c = FAM[fam]['abc']
    t, L1, L2 = tdata(fam, tau)
    th = t * L1
    p2 = t * (1 - a * t + c * t * t); p1 = 1 - 2 * a * t + 3 * c * t * t
    return ((L1 * L1 + L2) / (t * L1 * L1) - p1 / p2) / 2 + 1 / (2j * mp.pi * th * 2j * mp.im(tau))


def solve_tau(fam, r):
    def newton(tau, its, tol):
        for _ in range(its):
            if mp.im(tau) < 0.02: return None
            t, L1, _ = tdata(fam, tau)
            st = (t - r) / (2j * mp.pi * t * L1)
            if abs(st) > 0.05: st = st * 0.05 / abs(st)
            tau -= st
            if abs(st) < tol: return tau
        return None
    dps = mp.mp.dps; mp.mp.dps = 40; best = None
    starts = [mp.log(r) / (2j * mp.pi)] + [mp.mpc(x / 24, y) for y in (0.5, 0.3, 0.2, 0.12, 0.08) for x in range(-12, 13)]
    for s0 in starts:
        tt = newton(mp.mpc(s0), 200, mp.mpf(10) ** -30)
        if tt is not None and abs(tfun(fam, tt) - r) < 1e-25: best = tt; break
    mp.mp.dps = dps
    assert best is not None, (fam, r)
    return newton(mp.mpc(best), 400, mp.mpf(10) ** (-mp.mp.dps + 20))


def recog(val, basis, tol_digits=290):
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


def check_pf(fam, M=100):
    a, b, c = FAM[fam]['abc']; f = FAM[fam]
    prod = '*'.join(f'(1-q^{n}+O(q^{M}))^({cn(fam, n)})' for n in range(1, M) if cn(fam, n))
    pari(f'Tq={f["sgn"]}*q*{prod}')
    pari(f'Fq=sqrt(q*deriv(Tq,q)/(Tq*(1-{a}*Tq+{c}*Tq^2)))')
    pari('Ft=subst(Fq,q,serreverse(Tq))')
    res = pari(f'q*(1-{a}*q+{c}*q^2)*deriv(deriv(Ft,q),q)+(1-2*{a}*q+3*{c}*q^2)*deriv(Ft,q)+({c}*q-{b})*Ft')
    return all(pari(f'polcoef({res},{n},q)') == 0 for n in range(M - 5))


def local_solutions(fam, N):
    """Local solutions phi_A = 1 + O(s), phi_B = s + O(s^2) of PF at s = t - t_u, exactly in Q(t_u): an element is a
    pair (x0, x1) meaning x0 + x1*y with y = t_u, y^2 = 1/c."""
    a, b, c = FAM[fam]['abc']; ic = Fr(1, c)
    def mul(u, v): return (u[0] * v[0] + ic * u[1] * v[1], u[0] * v[1] + u[1] * v[0])
    def add(u, v): return (u[0] + v[0], u[1] + v[1])
    def sc(k, u): return (k * u[0], k * u[1])
    def inv(u):
        n = u[0] * u[0] - ic * u[1] * u[1]; return (u[0] / n, -u[1] / n)
    def shift(coeffs):           # polynomial in t (list, low first) -> polynomial in s, t = y + s
        out = [(Fr(0), Fr(0)) for _ in coeffs]
        for k, ak in enumerate(coeffs):
            yp = (Fr(1), Fr(0))
            for j in range(k, -1, -1):          # term C(k,j) y^(k-j) s^j
                pass
            for j in range(k + 1):
                ypow = (Fr(1), Fr(0))
                for _ in range(k - j): ypow = mul(ypow, (Fr(0), Fr(1)))
                out[j] = add(out[j], sc(Fr(ak) * comb(k, j), ypow))
        return out
    p2 = shift([0, 1, -a, c]); p1 = shift([1, -2 * a, 3 * c]); p0 = shift([-b, c])
    i0 = inv(p2[0]); sols = []
    Z = (Fr(0), Fr(0))
    for init in [((Fr(1), Fr(0)), Z), (Z, (Fr(1), Fr(0)))]:
        A = [init[0], init[1]]
        for n in range(N - 2):
            tot = Z
            for k in (1, 2, 3):
                j = n - k + 2
                if j >= 0: tot = add(tot, sc(j * (j - 1), mul(p2[k], A[j])))
            for k in (0, 1, 2):
                j = n - k + 1
                if j >= 0: tot = add(tot, sc(j, mul(p1[k], A[j])))
            for k in (0, 1):
                j = n - k
                if j >= 0: tot = add(tot, mul(p0[k], A[j]))
            A.append(sc(Fr(-1, (n + 2) * (n + 1)), mul(tot, i0)))
        sols.append(A)
    return sols


def Npoly(fam):
    a, b, c = FAM[fam]['abc']
    n = pari(f'numerator(deriv(t*(1-({a})*t+({c})*t^2)/(1-({c})*t^2)^2,t))')
    return n / pari.polcoef(n, 0)


def find_root_padic(m, l, uvw, prec):
    """sqrt(m) in Q_l at which (u + v sqrt m)/w has maximal valuation."""
    u, v, w = uvw
    best = None
    for f in pari.factorpadic(pari(f'X^2-({m})'), l, prec)[0]:
        if int(pari.poldegree(f)) != 1: return None
        r = -pari.polcoef(f, 0) / pari.polcoef(f, 1)
        val = int(pari.valuation(u + v * r, l))
        if best is None or val > best[0]: best = (val, r)
    return best[1]


def main(prec=int(os.environ.get('G1Z_PREC', 40)), N=int(os.environ.get('G1Z_N', 320)), only=None):
    data = json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_cm.json')))
    out = {'pf_checked': {}, 'poles': {}, 'series': []}
    sols_cache, lamu_cache = {}, {}
    for rec in data:
        fam = rec.get('fam', '').split()[0]
        if fam not in FAM or not rec['status'].startswith(rec['status'].split('/')[1]): continue
        if only and fam not in only: continue
        a, b, c = FAM[fam]['abc']; z = Fr(rec['z']); B = rec['B']; D = rec['D']; coef = rec['coef']
        num, den = z.numerator, z.denominator
        P = 1 - 4 * a * z + 16 * c * z * z
        ells = [int(l) for l in pari.factor(den)[0] if int(l) not in FAM[fam]['level'] or os.environ.get('G1Z_LEVEL')]
        if not ells: continue
        if fam not in out['pf_checked']:
            out['pf_checked'][fam] = check_pf(fam); print(fam, 'PF', out['pf_checked'][fam], flush=True)
            # the pole: lambda_u in Q(t_u)
            rc = mp.sqrt(mp.mpf(c)) if c > 0 else mp.sqrt(mp.mpc(c))
            pts = []
            for tu in (1 / rc, -1 / rc):
                tauu = solve_tau(fam, tu); pts.append((tfun(fam, tauu), lam_at(fam, tauu), tauu))
            beta = (pts[0][1] - pts[1][1]) / (pts[0][0] - pts[1][0]); alpha = pts[0][1] - beta * pts[0][0]
            R = recog(alpha, [mp.mpf(1)]) + recog(beta, [mp.mpf(1)])
            lamu_cache[fam] = R; out['poles'][fam] = {'tau_u': [mp.nstr(x[2], 20) for x in pts],
                                                     'lambda_u = l0 + l1 t_u': [str(x) for x in R],
                                                     'D_u': [disc_of(x[2]) for x in pts]}
            sols_cache[fam] = local_solutions(fam, N)
            print(fam, 'lambda_u =', R, 'D_u', out['poles'][fam]['D_u'], flush=True)
        Np = Npoly(fam)
        pol = pari(f'{den}*t*(1-({a})*t+({c})*t^2)-({num})*(1-({c})*t^2)^2')
        srec = {'fam': fam, 'z': str(z), 'B': B, 'D': D, 'fit': coef, 'ells': {}}
        for Fp in pari.factor(pol)[0]:
            deg = int(pari.poldegree(Fp)); co = [int(pari.polcoef(Fp, k)) for k in range(deg, -1, -1)]
            r = sorted(mp.polyroots(co, maxsteps=800, extraprec=1000), key=abs)[0]
            tau = solve_tau(fam, r); r = tfun(fam, tau); lt = lam_at(fam, tau); Dt = disc_of(tau)
            Rl = recog(lt, [r ** k for k in range(deg)])
            # the compositum Q(t_tau, sqrt c), so that both poles t_u = +-1/sqrt(c) are available at every l-adic point
            if int(pari.issquare(c)):
                Rc = pari.subst(Fp, 't', 'w'); at = pari(f'Mod(w,{Rc})'); bt = pari(int(pari.sqrtint(c)))
            else:
                cp = pari.polcompositum(pari.subst(Fp, 't', 'w'), pari(f'w^2-({c})'), 1)[0]
                Rc, at, bt = cp[0], cp[1], cp[2]
                # an integral, reduced primitive element, so that the l-adic coordinates are well conditioned
                pr = pari.polredbest(Rc, 1); Rn = pari.subst(pr[0], 'x', 'w'); ch = pari.subst(pari.lift(pr[1]), 'x', 'w')
                at = pari(f'Mod(subst(lift({at}),w,{ch}),{Rn})'); bt = pari(f'Mod(subst(lift({bt}),w,{ch}),{Rn})'); Rc = Rn
            for l in ells:
                for h in pari.factorpadic(Rc, l, prec)[0]:
                    k = int(pari.poldegree(h)); h = pari(h) / pari.pollead(h)
                    hy = pari(f'subst({h},w,y)')
                    emb = lambda e: pari.subst(pari.lift(e), 'w', pari(f'Mod(y,{hy})')) if str(pari.type(e)) == 't_POLMOD' else pari(e) * pari(f'Mod(1,{hy})')
                    T = emb(at); rootc = emb(bt)
                    Ap = B_ = Ad = Bd = None
                    lam_t = sum(pari(str(x)) * T ** kk for kk, x in enumerate(Rl))
                    Dg = pari('[1,0;0,-1]')
                    cl = pari(0); poles_used = []
                    for sgn in (1, -1):
                        tu = sgn / rootc
                        sv = T - tu; vs = pari(f'valuation(norm({sv}),{l})'); mord = Fr(int(vs), k)
                        if mord <= 0: continue
                        # the series at t_u converges only inside the disc that excludes the other pole
                        rho = Fr(int(pari(f'valuation(norm({2 / rootc}),{l})')), k)
                        if mord <= rho and not os.environ.get('G1Z_SHARED_DISC'):
                            poles_used.append(f'{mord}(outside the disc: other pole at {rho})'); cl = None; break
                        ys = sols_cache[fam]
                        A = B_ = Ad = Bd = pari(0); sp_ = pari(1)
                        ev = lambda pr: pari(f'{pr[0].numerator}/{pr[0].denominator}') + pari(f'{pr[1].numerator}/{pr[1].denominator}') * tu
                        for n in range(N - 1):
                            A += ev(ys[0][n]) * sp_; B_ += ev(ys[1][n]) * sp_
                            Ad += ev(ys[0][n + 1]) * (n + 1) * sp_; Bd += ev(ys[1][n + 1]) * (n + 1) * sp_
                            sp_ *= sv
                        lam_u = pari(str(lamu_cache[fam][0])) + pari(str(lamu_cache[fam][1])) * tu
                        Mu = pari.matrix(2, 2, [1, -lam_u, 0, 1])
                        Mt = pari.matrix(2, 2, [A, Ad - lam_t * A, B_, Bd - lam_t * B_])
                        try:
                            tr = pari.trace(Mu * Dg * Mu ** -1 * Mt * Dg * Mt ** -1)
                        except Exception:
                            poles_used.append(f'{mord}(transport matrix singular to working precision)'); cl = None; break
                        sval = pari.subst(Np, 't', T) / (1 - c * T ** 2) ** 2
                        ru = pari.subst(Np, 't', tu) / (tu * (2 - a * tu))
                        cl += -(pari(str(B)) * pari(f'{num}/{den}') / (2 * sval)) * ru * pari(str(mord)) * tr
                        poles_used.append(str(mord))
                    if not poles_used: continue
                    if cl is None:
                        ent = {'factor': str(Fp), 'deg_h': k, 'D_tau': Dt, 'ord_l(t-t_u)': poles_used[-1], 'c_l': 'not computed: the two poles meet mod l', 'match': None}
                        srec['ells'].setdefault(str(l), []).append(ent); print(fam, z, l, ent, flush=True); continue
                    mord = '+'.join(poles_used)
                    cl = pari.lift(cl)
                    # constant? (cl is a polynomial in y with l-adic coefficients)
                    hi = [pari.polcoef(cl, j, 'y') for j in range(1, k)]
                    const = pari.polcoef(cl, 0, 'y')
                    okc = all(x == 0 or int(pari.valuation(x, l)) > prec // 2 for x in hi)
                    ent = {'factor': str(Fp), 'deg_h': k, 'D_tau': Dt, 'ord_l(t-t_u)': str(mord),
                           'lambda_tau': [str(x) for x in Rl], 'constant': bool(okc)}
                    const = const + pari(f'O({l}^{prec - 6})')
                    ent['c_l^2'] = str(pari.bestappr(const ** 2))
                    rat = pari.bestappr(const); sq2 = pari.bestappr(const ** 2)
                    if str(pari.type(sq2)) in ('t_INT', 't_FRAC') and int(pari.issquare(sq2)):
                        ent['c_l'] = str(rat)
                        twisted = any(kk.startswith('b') for kk in coef)
                        if not twisted:
                            ent['pred'] = coef.get(f'q{l}', '0'); ent['match'] = Fr(ent['c_l']) == Fr(ent['pred'])
                        else:
                            split = int(pari.kronecker(D, l)) == 1
                            ent['pred'] = '0 (l not split in Q(sqrt m))' if not split else 'twisted'
                            ent['match'] = (not split) and Fr(ent['c_l']) == 0
                    else:
                        m = D // 4 if D % 4 == 0 else D
                        key = [kk for kk in coef if kk.startswith(f'b{l}^')]
                        ent['m'] = m
                        if key:
                            e = int(key[0].split('^')[1].split('[')[0]); uvw = tuple(int(x) for x in key[0].split('[')[1].rstrip(']').split(','))
                            sq = find_root_padic(m, l, uvw, prec)
                            q = pari.bestappr(const * sq)
                            ent['c_l*sqrt(m)'] = str(q); ent['alpha'] = key[0]
                            ent['pred'] = str(Fr(coef[key[0]]) * e / 2)
                            ent['match'] = str(pari.type(q)) in ('t_INT', 't_FRAC') and Fr(str(q)) == Fr(ent['pred'])
                        else:
                            ent['c_l*sqrt(m)'] = 'no fitted element'; ent['match'] = False
                    srec['ells'].setdefault(str(l), []).append(ent)
                    print(fam, z, l, {kk: ent[kk] for kk in ent if kk in ('D_tau', 'deg_h', 'ord_l(t-t_u)', 'constant', 'c_l', 'pred', 'match', 'c_l*sqrt(m)', 'c_l^2')}, flush=True)
        out['series'].append(srec)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'local_terms' + ('_' + '_'.join(only) if only else '') + '.json'), 'w') as fh:
        json.dump(out, fh, indent=1)


if __name__ == '__main__':
    main(only=sys.argv[1:] or None)
