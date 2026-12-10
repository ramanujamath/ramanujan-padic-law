"""Level 1, d = 43 and d = 67: Hesse sections from the norm form (notes, Subsection subsec:normform).

Input, found by hesse_norm.py (d = 43) and hesse_norm_mixed.py (d = 67), integers throughout:
    G(W),  B(s) = s^n + sum b_j sqrt(-3)^((n-j) mod 2) s^j,  eta = s + msign*m*sqrt(-3),  c = -1, kappa = kk*i.
Rebuild
    R2 = B B~, R1 = G R2, D = c t (W^2+3W+9) G^3, E1 = (D - W R1)/6,
    Psi = kappa eta B^3,  M = Even(Psi)/sqrt(108),  P = t E1 + s M,  R = -t R1,
then check P^3 + P~^3 + W R P P~ = R^3 identically, evaluate D_chi(beta) (Prop. hessebeta),
compare with Im(tau0) R(h1)(tau0), and compute c' = -(25/3) z A R(h1)(tau0) / (sqrt(1-z) L(2,chi)).
Usage: python3 level1_norm_sections.py [d ...]    (default 43 67; about 10 s)
"""
import json, os, sys
import mpmath as mp
import sympy as sp

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
from level1_hesse_sections import beta_D_general_common, Lchi

s = sp.symbols('s')
q = sp.sqrt(-3)

DATA = {
    # d: (w0, G coefficients low->high, b_j low->high (B monic), msign, kk, chi disc, z, A, c_table)
    43: (-240, [93, 1], [9261, -539, 252, -3], 1, -2, -15, sp.Rational(-1, 512000), 5418, sp.Rational(5, 64)),
    67: (-1320, [90729, 858, 1], [195458751, 6305121, 1544265, 13824, 2367, 7], -1, 2, -1320,
         sp.Rational(-1, 85184000), 261702, sp.Rational(5, 104)),
}


def build(d):
    w0, Gc, bc, msign, kk, disc, z, A, ctab = DATA[d]
    n = len(bc)
    W = w0 - s ** 2
    t = s ** 2
    B = s ** n + sum(b * q ** ((n - j) % 2) * s ** j for j, b in enumerate(bc))
    m = sp.sqrt(sp.Rational(3 - w0, 3))
    eta = s + msign * m * q
    G = sum(g * W ** i for i, g in enumerate(Gc))
    R2 = sp.expand(B * B.subs(s, -s))
    R1 = sp.expand(G * R2)
    D = sp.expand(-t * (W ** 2 + 3 * W + 9) * G ** 3)
    E1 = sp.expand((D - W * R1) / 6)
    Psi = sp.Poly(sp.expand(kk * sp.I * eta * B ** 3), s)
    even = sum(Psi.coeff_monomial(s ** j) * s ** j for j in range(0, Psi.degree() + 1, 2))
    M = sp.expand(even / sp.sqrt(108))
    P = sp.expand(t * E1 + s * M)
    R = sp.expand(-t * R1)
    return P, R, W


def main(ds):
    mp.mp.dps = 60
    X = json.load(open(os.path.join(here, '..', 'data', 'level1_deltaX.json')))
    out = {}
    for d in ds:
        w0, Gc, bc, msign, kk, disc, z, A, ctab = DATA[d]
        P, R, W = build(d)
        H = sp.expand(P ** 3 + P.subs(s, -s) ** 3 + W * R * P * P.subs(s, -s) - R ** 3)
        Pc = [sp.nsimplify(c) for c in reversed(sp.Poly(P, s).all_coeffs())]
        Rc = [sp.nsimplify(c) for c in reversed(sp.Poly(R, s).all_coeffs())]
        print(f'd = {d}: deg P = {len(Pc)-1}, deg R = {len(Rc)-1}, integer coefficients:',
              all(c.is_integer for c in Pc + Rc), ', Hesse identity:', H == 0)
        print('   P =', sp.Poly(P, s).as_expr())
        print('   R =', sp.factor(R))
        lam0 = mp.sqrt(4 * w0)          # = i sqrt(4|w0|)
        v = [beta_D_general_common([mp.mpf(int(c)) for c in Pc], [mp.mpf(int(c)) for c in Rc], sg * lam0) for sg in (1, -1)]
        Dchi = (v[0] - v[1]) / 2
        L = Lchi(disc)
        Rv = mp.mpf(X[str(d)]['X'])
        y0 = mp.sqrt(d) / 2
        print('   trivial part', mp.nstr((v[0] + v[1]) / 2, 3),
              f'  D_chi/(sqrt{abs(disc)} L(2,chi_{disc})) =', mp.nstr(Dchi / (mp.sqrt(abs(disc)) * L), 40))
        ratio = Dchi / (y0 * Rv)
        print('   D_chi / (Im tau0 R(h1)(tau0)) =', mp.nstr(ratio, 45))
        Rex = abs(Dchi) / (40 * y0)
        rad = sp.sqrt(abs(disc) * d)                      # sympy simplifies the square root
        rat = sp.nsimplify(mp.nstr(Rex / L / mp.mpf(sp.N(rad, 70)), 40), rational=True, tolerance=sp.Rational(1, 10 ** 30))
        print(f'   R(h1)(tau0) = {sp.nsimplify(rat * rad)} L(2,chi_{disc})', '  check vs data:', mp.nstr(Rex - Rv, 3),
              '  D_chi =', sp.nsimplify(sp.nsimplify(mp.nstr(Dchi / (mp.sqrt(abs(disc)) * L), 40), rational=True, tolerance=sp.Rational(1, 10 ** 30)) * sp.sqrt(abs(disc))), 'L')
        cprime = -mp.mpf(25) / 3 * mp.mpf(sp.N(z, 70)) * A * Rv / (mp.sqrt(1 - mp.mpf(sp.N(z, 70))) * L)
        print("   c' =", mp.nstr(cprime, 40), ' table c =', ctab, ' diff', mp.nstr(cprime - mp.mpf(sp.N(ctab, 70)), 3))
        out[d] = dict(P=[str(c) for c in Pc], R=[str(c) for c in Rc])
    return out


if __name__ == '__main__':
    ds = [int(a) for a in sys.argv[1:]] or [43, 67]
    out = main(ds)
    for d, v in out.items():
        fn = os.path.join(here, '..', 'data', f'level1_section_d{d}.json')
        if not os.path.exists(fn):
            json.dump(v, open(fn, 'w'), indent=1)
            print('wrote', fn)
