"""Exact values of lambda_tau for (10,3,9), from the Ramanujan relation (Lemma lem:lamexact).

lambda = f0'/f0 + tau'/(2i Im tau) (' = d/dt) is the function
    lambda = (x'/(2x)) * e + 9t/(1-9t^2),   e = delta_2 F/(F^2 s),
on X_0(6).  e is Atkin-Lehner invariant and e = -A/B on Z_z = x^{-1}(z) by lem:ramrel, so on Z_z
    lambda = x'(t)/(2z) * (-A/B) + 9t/(1-9t^2).
At the poles u0, u1 (fixed points of an Atkin-Lehner involution) delta_4(F^2 s) vanishes and
    lambda(u) = lim_{t -> t(u)} ( -s'/(4s) + 9t/(1-9t^2) ).
The script reduces the formula modulo each irreducible factor of the numerator of x - z,
compares it with the values recognised by lindep in b_local_2_3.json, and writes lambda_exact.json.
"""
import json, os
import sympy as sp

t = sp.symbols('t')
x = t * (1 - t) * (1 - 9 * t) / (1 - 9 * t**2)**2
s = (9 * t**2 - 18 * t + 1) * (9 * t**2 - 2 * t + 1) / (1 - 9 * t**2)**2
SER = [('1/54', 1, 5), ('1/100', 3, 16), ('-1/12', 3, 8), ('1/324', 13, 80), ('-1/108', 13, 56),
       ('-1/2700', 253, 1976), ('-1/24300', 2239, 22568), ('1/39204', 899, 9520)]   # (z, A, B) of lem:ramrel
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', 'data', 'anomalous', 'b_local')


def reduce_mod(expr, Fp):
    """expr in Q(t), returned as a polynomial of degree < deg Fp equal to it on the roots of Fp."""
    n, d = sp.fraction(sp.cancel(expr))
    n, d = sp.Poly(n, t), sp.Poly(d, t)
    assert d.gcd(Fp).degree() == 0
    inv = sp.invert(d.as_expr(), Fp.as_expr(), t)
    return sp.Poly(sp.expand(n.as_expr() * inv), t).rem(Fp)


def main():
    assert sp.simplify(s**2 - (1 - 40 * x + 144 * x**2)) == 0
    numer = sp.Poly(sp.fraction(sp.cancel(x))[0], t)
    lind = json.load(open(os.path.join(DATA, 'b_local_2_3.json')))['lambda']
    out, ok = {}, True
    pole = -s.diff(t) / (4 * s) + 9 * t / (1 - 9 * t**2)
    for name, t0, want in [('u0', sp.Rational(-1, 3), sp.Rational(3, 2)), ('u1', sp.Rational(1, 3), sp.Rational(-3, 2))]:
        v = sp.limit(pole, t, t0)
        ok &= (v == want)
        out[name] = str(v)
        print(name, 'lambda =', v)
    ok &= (sp.Rational(lind['u1']['lam']) == -sp.Rational(3, 2))
    xp = x.diff(t)
    for zs, A, B in SER:
        z = sp.Rational(zs)
        lam = xp / (2 * z) * sp.Rational(-A, B) + 9 * t / (1 - 9 * t**2)
        facs = [f for f, _ in sp.factor_list(sp.Poly(numer.as_expr() - z * sp.fraction(sp.cancel(x))[1], t))[1]]
        out[zs] = []
        for Fp in facs:
            Fp = sp.Poly(Fp, t)
            R = reduce_mod(lam, Fp)
            coeffs = [R.as_expr().coeff(t, i) for i in range(Fp.degree())]
            match = None
            for f in lind[zs]:
                if sp.Poly(sp.sympify(f['F'].replace('^', '**')), t).monic() == Fp.monic():
                    match = [sp.Rational(c) for c in f['lam']] == coeffs
            ok &= bool(match)
            out[zs].append({'factor': str(Fp.as_expr()), 'lambda_tau': [str(c) for c in coeffs], 'equals_lindep': match})
            print(zs, Fp.as_expr(), [str(c) for c in coeffs], 'equals lindep:', match)
    out['all_match'] = bool(ok)
    json.dump(out, open(os.path.join(DATA, 'lambda_exact.json'), 'w'), indent=1)
    print('all match:', ok)


if __name__ == '__main__':
    main()
