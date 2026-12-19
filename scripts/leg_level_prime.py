"""Local terms of the Legendre-type series at the level prime (round 28): Leg54 at 3 and Leg32 at 2.

Method of Lemmas lem:wildgraph, lem:wildD (families section): over a Galois cover of the j-line of level prime to l on
which the curves have good reduction (Legendre at 3, Hesse at 2), V is constant on the largest disc Delta_u around the
pole on which the cover splits; at the boundary point zeta_u the stabilizer D acts on V and F(zeta_u) = V^D.

Part A (Leg54 at 3).  On X_0(3) with w = 2t - 1 = t/t_u - 1, j = 27(1+8t)^3/(t(1-t)^3) has Taylor coefficients b_n of
3-adic order 3 for all n (checked to n = 40; the partial fractions have poles at w = +-1 only), so t -> j is injective on
rel > 0 with ord(j - j_u) = 3 + rel.  On the Legendre side a root lam_u of j(lam) = 54000 (in Q(sqrt3)) has
|lam_u| = |lam_u - 1| = 1, Taylor orders 7/2, 3, 3/2, 2, 2, 0, ... and >= 0 for n >= 3 (partial fractions), so s0 = 1,
attained only at n = 3: the image radius is 7/2 + 1 = 9/2 and the local degree at the boundary is 3.  Hence
Delta_u = {rel > 3/2} and D_{zeta_u} = C_3 = <sigma>, sigma(lam) = 1/(1-lam).  The three Legendre parameters over u that
meet at zeta_u are lam_0 = 8 + 4 sqrt3, sigma lam_0 = -7 + 4 sqrt3, sigma^2 lam_0 = (8 + 4 sqrt3)/16 (pairwise distance
ord_3 = 1).  The projection of the residue J_u onto F(zeta_u) is the average of J at these three CM points, transported to
lam_0 along the residue disc of the Legendre line (where the Legendre curves have good reduction, so V is constant).  If
this average is 0, the chain of u stops at zeta_u, and
    c_3 = K max(0, rel(tau,u) - 3/2) tr(J_u J_tau),   K = lam B z / (2(1 - lam z)).

Usage: python3 scripts/leg_level_prime.py  -> data/anomalous/outside/leg_level_prime.json
"""
import os, sys, json
from fractions import Fraction as Fr
import mpmath as mp
import cypari2

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import leg_g1z_local as LG

pari = LG.pari
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')


def qmul(u, v, m): return (u[0] * v[0] + m * u[1] * v[1], u[0] * v[1] + u[1] * v[0])
def qadd(u, v): return (u[0] + v[0], u[1] + v[1])
def qsc(k, u): return (k * u[0], k * u[1])
def qinv(u, m):
    n = u[0] * u[0] - m * u[1] * u[1]; return (u[0] / n, -u[1] / n)


def legendre_local(x0, m, N, k0=Fr(1, 4)):
    """phi_A = 1 + O(s^2), phi_B = s + O(s^2) of lam(1-lam) f'' + (1-2lam) f' - k0 f = 0 at lam = x0 + s,
    x0 = (a, b) meaning a + b sqrt m; coefficients as pairs."""
    one = (Fr(1), Fr(0)); Z = (Fr(0), Fr(0))
    P20 = qadd(x0, qsc(-1, qmul(x0, x0, m))); P21 = qadd(one, qsc(-2, x0)); P22 = (Fr(-1), Fr(0))
    P10 = P21; P11 = (Fr(-2), Fr(0)); P0 = (-k0, Fr(0))
    inv0 = qinv(P20, m); sols = []
    for init in ((one, Z), (Z, one)):
        a = list(init)
        for n in range(N - 2):
            tot = qadd(qsc((n + 1) * n, qmul(P21, a[n + 1], m)), qsc(n * (n - 1), qmul(P22, a[n], m)))
            tot = qadd(tot, qsc(n + 1, qmul(P10, a[n + 1], m)))
            tot = qadd(tot, qsc(n, qmul(P11, a[n], m)))
            tot = qadd(tot, qmul(P0, a[n], m))
            a.append(qsc(Fr(-1, (n + 2) * (n + 1)), qmul(tot, inv0, m)))
        sols.append(a)
    return sols


def lam_point(val_num):
    """lambda (second eigenline) at the Legendre point lam = val_num, from tau; uses the Leg32 t-line t = lambda(2 tau')."""
    tau = LG.solve_tau('L32', val_num)
    return tau, LG.lam_at('L32', tau)


def partA(N=int(os.environ.get('LEG_N', 300)), prec=int(os.environ.get('LEG_PREC', 300))):
    m = 3; s3 = mp.sqrt(3)
    pts = [(Fr(8), Fr(4)), (Fr(-7), Fr(4)), (Fr(1, 2), Fr(1, 4))]          # lam_0, sigma lam_0, sigma^2 lam_0
    # sigma(lam) = 1/(1-lam) permutes them cyclically
    for k in range(3):
        a, b = pts[k]; den = (1 - a) ** 2 - 3 * b ** 2
        nxt = ((1 - a) / den, b / den)
        assert nxt == pts[(k + 1) % 3], (k, nxt)
    rec = []
    for (a, b) in pts:
        v = mp.mpf(a.numerator) / a.denominator + mp.mpf(b.numerator) / b.denominator * s3
        tau, lp = lam_point(v)
        R = LG.recog(lp, [mp.mpf(1), s3])
        rec.append({'lam': f'{a}+{b}*sqrt3', 'tau': mp.nstr(tau, 15), 'D': LG.disc_of(tau), 'lambda_P': [str(R[0]), str(R[1])]})
        print(rec[-1], flush=True)
    sols = legendre_local(pts[0], m, N)
    Y = pari(f'Mod(y,y^2-3)')
    def emb(q): return pari(f'{q[0].numerator}/{q[0].denominator}+O(3^{prec})') + pari(f'{q[1].numerator}/{q[1].denominator}+O(3^{prec})') * Y
    Js = []
    for k, (a, b) in enumerate(pts):
        s = (a - pts[0][0], b - pts[0][1])
        sv = emb(s); A = B_ = Ad = Bd = pari(0); sp_ = pari(1)
        for n in range(N - 1):
            A += emb(sols[0][n]) * sp_; B_ += emb(sols[1][n]) * sp_
            Ad += emb(qsc(n + 1, sols[0][n + 1])) * sp_; Bd += emb(qsc(n + 1, sols[1][n + 1])) * sp_
            sp_ *= sv
        lamP = emb((Fr(rec[k]['lambda_P'][0]), Fr(rec[k]['lambda_P'][1])))
        M = pari.matrix(2, 2, [A, Ad - lamP * A, B_, Bd - lamP * B_])
        Js.append(M * pari('[1,0;0,-1]') * M ** -1)
    Jbar = (Js[0] + Js[1] + Js[2]) / 3
    pair = {}
    for (i, k) in ((0, 1), (0, 2), (1, 2)):
        tr = pari.lift(pari.trace(Js[i] * Js[k]))
        c0 = pari.polcoef(tr, 0, 'y'); c1 = pari.polcoef(tr, 1, 'y')
        pair[f'{i}{k}'] = {'agrees_with_-1_to_3^': int(pari.valuation(c0 + 1, 3)), 'sqrt3_part_val': int(pari.valuation(c1, 3)) if c1 != 0 else 'exact 0'}
    def val(x):
        L = pari.lift(x)
        return min(int(pari.valuation(pari.polcoef(L, i, 'y'), 3)) for i in range(2))
    out = {'points': rec, 'pairwise_traces': pair,
           'Jbar_entry_valuations': [val(Jbar[i, j]) for i in range(2) for j in range(2)],
           'J0_entry_valuations': [val(Js[0][i, j]) for i in range(2) for j in range(2)]}
    print(out, flush=True)
    return out


def newton_data(jexpr, var, x0, field, ell, N=40):
    """ord_ell of the Taylor coefficients of jexpr(var) at var = x0 (x0 a root of field, or rational)."""
    pari(f'Kf=nfinit({field})'); pari(f'pr=idealprimedec(Kf,{ell})[1]'); pari('ee=pr[3]')
    pari(f'J({var})={jexpr}'); pari(f'X0=Mod({x0},{field})'); pari(f'T=J(X0+x+O(x^{N + 2}))')
    pari('vv(a)=if(a==0,1000,nfeltval(Kf,lift(a),pr)/ee)')
    v = [str(t) for t in pari(f'vector({N},n,vv(polcoef(T,n,x)))')]
    return {'x0': str(x0), 'field': field, 'ord_x0': str(pari('vv(X0)')), 'ord_m_n': v}


def slopes(v):
    v = [Fr(x) for x in v]
    best = max(((v[0] - v[n]) / n, n + 1) for n in range(1, len(v)))
    attained = [n + 1 for n in range(1, len(v)) if (v[0] - v[n]) / n == best[0]]
    return {'s0': str(best[0]), 'attained_at_n': attained, 'R': str(v[0] + best[0])}


def partB():
    """Leg32 at 2: X_0(4) -> X(1) is j = 16(t^2+14t+1)^3/(t(1-t)^4) (j(i/2) = 287496); Hesse cover
    j = 27 mu^3 (mu^3+8)^3/(mu^3-1)^3 (A_4, level 3).  Over 287496 the Hesse roots are the roots of
    mu^4 - 22 mu^3 + 8 mu + 22 (totally ramified at 2, ord mu = 1/4, mu^3 - 1 a unit) and an octic."""
    tside = newton_data('16*(t^2+14*t+1)^3/(t*(1-t)^4)', 't', '1/2+0*y', 'y-1', 2)   # in s = t - 1/2; rel = ord(2s)
    hesse = newton_data('27*m^3*(m^3+8)^3/(m^3-1)^3', 'm', 'y', 'y^4-22*y^3+8*y+22', 2)
    return {'t_side': tside, 'hesse': hesse, 'hesse_slopes': slopes(hesse['ord_m_n'])}


def partA_taylor():
    tside = newton_data('27*(1+8*t)^3/(t*(1-t)^3)', 't', '1/2+0*y', 'y-1', 3)
    leg = newton_data('256*(l^2-l+1)^3/(l^2*(l-1)^2)', 'l', '8+4*y', 'y^2-3', 3)
    return {'t_side': tside, 'legendre': leg, 'legendre_slopes': slopes(leg['ord_m_n'])}


if __name__ == '__main__':
    res = {'Leg54_at_3_taylor': partA_taylor(), 'Leg32_at_2_taylor': partB()}
    print(json.dumps(res, indent=0)[:3000], flush=True)
    res['Leg54_at_3'] = partA()
    with open(os.path.join(ROOT, 'data', 'anomalous', 'outside', 'leg_level_prime.json'), 'w') as fh:
        json.dump(res, fh, indent=1)
