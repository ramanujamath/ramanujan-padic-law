"""Turn the fit_quartic.json coordinate fits into element form.
For each generator g the fitted functional  x -> sum_k c_{g,k} x_k  (x_k = power-basis coordinates of
l_p(g) = (g^N-1)/p) equals x -> Tr_{F/Q}(theta_g x) for a unique theta_g in F.  We compute theta_g and test whether
all theta_g are rational multiples of a single theta; then X_p = Tr(theta * l_p(gamma)) with gamma = prod g^{q_g}."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_quartic import *

def elements(rec):
    i = rec['i']
    fam, z, A, B, D = SERIES[i]
    S = sorted(set(sp.primefactors(abs(z.numerator * z.denominator * A * B) * 6)))
    f, bnf, units, sunits = gens(t0_poly(i), S, D)
    gl = units + sunits
    d = int(pari.poldegree(f))
    # trace matrix T[j][k] = Tr(x^j x^k)
    T = pari.matrix(d, d, [pari.trace(pari.Mod(pari('x') ** (j + k), f)) for j in range(d) for k in range(d)])
    Ti = T ** -1
    coef = [Fr(c) for c in rec['coef']]
    thetas = []
    for gi in range(len(gl)):
        c = coef[gi * d:(gi + 1) * d]
        if not any(c): continue
        # theta = sum_j t_j x^j with sum_j t_j Tr(x^{j+k}) = c_k  ->  t = T^{-1} c
        cv = pari.matrix(d, 1, [pari(f'{x.numerator}/{x.denominator}') for x in c])
        t = Ti * cv
        th = sum(t[j, 0] * pari('x') ** j for j in range(d))
        thetas.append((gi, th))
    base = thetas[0][1]
    mult = []
    for gi, th in thetas:
        q = pari.lift(pari.Mod(th, f) / pari.Mod(base, f))
        mult.append((gi, str(q)))
    prop = all(pari.poldegree(pari(q)) <= 0 for _, q in mult)
    gamma = None
    if prop:
        gamma = [(str(gl[gi]), q) for gi, q in mult]
    return dict(i=i, field=str(f), degree=d, disc=str(pari.factor(pari.nfdisc(f))), proportional=prop,
                theta=str(base), gamma=gamma, ngen=len(thetas))

if __name__ == '__main__':
    recs = json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_quartic.json')))
    out = []
    for r in recs:
        if 'coef' not in r or r['i'] not in [33, 62, 64] + [x for x in range(74)]: continue
        try: e = elements(r)
        except Exception as ex: e = dict(i=r['i'], status='error ' + repr(ex)[:200])
        out.append(e); print(json.dumps(e)[:600], flush=True)
    json.dump(out, open(os.path.join(ROOT, 'data', 'anomalous', 'p2_elements.json'), 'w'), indent=1)
