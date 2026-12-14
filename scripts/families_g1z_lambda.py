"""Exact check of the values lambda_tau, lambda_u in the five families (and (10,3,9)).

lem:lamexact (ii), (iii) of notes/proof_sketch/anomalous_series_draft.tex, transplanted to the family
x = t(1-at+ct^2)/(1-ct^2)^2, P(x) = 1-4ax+16cx^2... here written as Q(t) = P(x(t)) (1-ct^2)^4:
  (ii)  lambda_tau = -(A/B) x'(t_tau)/(2z) + c t_tau/(1-c t_tau^2)   on every irreducible factor of x - z,
  (iii) lambda_u   = -Q'(t_u)/(8 Q(t_u))                              at the poles 1 - c t_u^2 = 0.
The left-hand sides are the values recognized by lindep at 300 digits in scripts/families_g1z_local.py
(stored in data/anomalous/families/g1z/local_terms_<fam>.json); A, B are those of data/anomalous/fit_cm.json.
Output: data/anomalous/families/g1z/lambda_exact.json.
"""
import json, glob, os
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, '..', 'data', 'anomalous')
t = sp.symbols('t')
FAMP = {'6A': (7, 2, -8), 'L5': (11, 3, -1), 'L8': (12, 4, 32), '(17,6,72)': (17, 6, 72), 'L9': (9, 3, 27), '(10,3,9)': (10, 3, 9)}
LAMU = {'(10,3,9)': sp.Rational(-9, 2), '6A': 4, 'L5': sp.Rational(1, 2), 'L8': -16, '(17,6,72)': -36, 'L9': sp.Rational(-27, 2)}
fit = {}
for e in json.load(open(os.path.join(D, 'fit_cm.json'))):
    k = e['fam'].split(' ')[0]; fit[(k if k in FAMP else e['fam'], e['z'])] = e
out = {}
for f in sorted(glob.glob(os.path.join(D, 'families', 'g1z', 'local_terms_*.json'))):
    fam = f.split('local_terms_')[1][:-5]; a, _, c = FAMP[fam]
    x = t * (1 - a * t + c * t ** 2) / (1 - c * t ** 2) ** 2; xp = sp.diff(x, t)
    Q = sp.cancel(sp.together((1 - a * x + c * x ** 2) * (1 - c * t ** 2) ** 4))
    lu = sp.cancel(-sp.diff(Q, t) / (8 * Q)); n, d = sp.fraction(lu); W = sp.Poly(1 - c * t ** 2, t)
    lu_red = sp.rem(sp.Poly(n, t) * sp.invert(sp.Poly(d, t), W), W).as_expr()
    rec = {'lambda_u formula': str(lu_red), 'lambda_u lindep': str(LAMU[fam] * t), 'poles match': sp.simplify(lu_red - LAMU[fam] * t) == 0, 'factors': []}
    for s in json.load(open(f))['series']:
        e = fit[(fam, s['z'])]; A = sp.Rational(e['A']); B = sp.Rational(e['B']); z = sp.Rational(s['z']); seen = set()
        for l, ents in s['ells'].items():
            for en in ents:
                if 'lambda_tau' not in en or en['factor'] in seen: continue
                seen.add(en['factor']); Fp = sp.Poly(sp.sympify(en['factor'].replace('^', '**')), t)
                num, den = sp.fraction(sp.together(-(A / B) * xp / (2 * z) + c * t / (1 - c * t ** 2)))
                r = sp.rem(sp.Poly(num, t) * sp.invert(sp.Poly(den, t), Fp), Fp)
                got = sp.Poly(sum(sp.Rational(v) * t ** k for k, v in enumerate(en['lambda_tau'])), t)
                rec['factors'].append({'z': s['z'], 'factor': en['factor'], 'match': r == got})
    rec['all match'] = rec['poles match'] and all(x['match'] for x in rec['factors'])
    out[fam] = rec; print(fam, len(rec['factors']), 'factors; all match:', rec['all match'])
json.dump(out, open(os.path.join(D, 'families', 'g1z', 'lambda_exact.json'), 'w'), indent=1, default=str)
