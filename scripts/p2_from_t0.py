"""Test of the transformation mechanism: is the p^2 term X_p a small rational combination of the Im-logs (in the
quadratic field k of fit_quadsub_all.json) of the relative norms N_{F/k}(E) of the explicit algebraic numbers
E in {t0, 1 - a t0 + c t0^2, 1 - c t0^2, 1 + c t0^2 ... } attached to the CM root t0 of x(t) = z,  plus Fermat quotients?
F = Q(t0, sqrt D).  Fit on 150 primes, check on the rest."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import *
from fit_quartic import t0_poly, pari, FAMILIES
from fit_quadsub import blog_feat

def run(i, rec):
    fam, z, A, B, D = SERIES[i]
    if FAMILIES[fam][0] != 'cb': return dict(i=i, status='not cb')
    a, b, c = FAMILIES[fam][1]
    m = None
    for k_ in rec['terms']:
        if '[' in k_: m = int(k_.split('[')[1].split(']')[0])
    S = sorted(set(sp.primefactors(abs(z.numerator * z.denominator * A * B) * 6)))
    tp = t0_poly(i)
    f0 = pari(str(tp.as_expr()).replace('T', 'x').replace('**', '^'))
    red = pari.polredbest(f0, 1); f0m = red[0]; t0old = pari.lift(red[1])     # t0 = t0old(root of f0m)
    comp = pari.polcompositum(f0m, pari(f'x^2-({D})'), 1)
    comp = comp[len(comp) - 1]
    pol = comp[0]; al = pari.lift(comp[1])
    t0 = pari.Mod(pari.subst(t0old, 'x', al), pol)
    assert pari.subst(f0, 'x', t0) == 0
    Es = {'t0': t0, 'P': 1 - a * t0 + c * t0 ** 2, 'Q': 1 - c * t0 ** 2, 'Qp': 1 + c * t0 ** 2, '1-t0': 1 - t0,
          'dlog': 1 + (-a * t0 + 2 * c * t0 ** 2) / (1 - a * t0 + c * t0 ** 2) + 4 * c * t0 ** 2 / (1 - c * t0 ** 2),
          '1+ct0': 1 + c * t0, '1-at0': 1 - a * t0}
    feats_el = []
    if m is not None:
        # embed k = Q(sqrt m) into F and take relative norms via the Galois-orbit product over Gal(F/k)
        W_ = pari.varhigher('w'); sqm = pari.lift(pari.nfroots(pol, W_ ** 2 - m)[0])
        nfF = pari.nfinit(pol)
        rnf = pari.rnfequation(pari(f'y^2-({m})'), pari.subst(pol, 'x', 'x'), 1) if False else None
        auts = pari.nfgaloisconj(nfF)
        fix = [s for s in auts if pari.subst(pari.lift(pari.Mod(sqm, pol)), 'x', s) % pol == sqm % pol] if False else None
        G = []
        for s in auts:
            img = pari.Mod(pari.subst(sqm, 'x', s), pol)
            if img == pari.Mod(sqm, pol): G.append(s)
        for nm, E in Es.items():
            prod = pari.Mod(1, pol)
            for s in G: prod *= pari.Mod(pari.subst(pari.lift(E), 'x', s), pol)
            # express prod in Q(sqrt m): prod = u + v*sqm
            Lr = pari.lift(prod)
            # solve u + v*sqm = Lr in the power basis
            d = int(pari.poldegree(pol))
            M = pari.matrix(d, 2, [x for k in range(d) for x in (1 if k == 0 else 0, pari.polcoef(sqm, k))])
            rhs = pari.matrix(d, 1, [pari.polcoef(Lr, k) for k in range(d)])
            sol = pari.matsolve(pari.mattranspose(M) * M, pari.mattranspose(M) * rhs)
            u, v = sol[0, 0], sol[1, 0]
            feats_el.append((nm, pari(f'({u})+({v})*x')))
    rows = []; F = []
    names = [f'q{l}' for l in S] + [f'I[{n}]' for n, _ in feats_el]
    fk = pari(f'x^2-({m})') if m is not None else None
    for p, r in p2_rows(i):
        if p < 100: continue
        fe = [blog_feat(fk, g, p) for _, g in feats_el]
        if any(x is None for x in fe): continue
        rows.append((p, r)); F.append([fq(l, p) for l in S] + fe)
        if len(rows) >= 450: break
    nf = len(names); feats = [[row[j] for row in F] for j in range(nf)]
    fitn = 150
    sol = lll_fit(rows[:fitn], [x[:fitn] for x in feats])
    if not sol: return dict(i=i, status='no sol')
    bb = min(sol, key=lambda v: max(abs(x) for x in v))
    ok = bad = 0
    for j in range(fitn, len(rows)):
        p = rows[j][0]
        if bb[-1] % p == 0: continue
        val = sum(bb[k] * feats[k][j] for k in range(nf)) * pow(bb[-1], -1, p) % p
        ok += val == rows[j][1]; bad += val != rows[j][1]
    return dict(i=i, fam=fam, z=str(z), m=m, heldout=f'{ok}/{ok + bad}', height=max(map(abs, bb)),
                fit={n: str(Fr(c_, bb[-1])) for n, c_ in zip(names, bb[:-1]) if c_},
                elements={n: str(g) for n, g in feats_el})

if __name__ == '__main__':
    recs = {r['i']: r for r in json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_quadsub_all.json')))}
    out = []
    for i in map(int, sys.argv[1:]):
        try: r = run(i, recs[i])
        except Exception as e: r = dict(i=i, status='error ' + repr(e)[:300])
        out.append(r); print(json.dumps(r), flush=True)
        json.dump(out, open(os.path.join(ROOT, 'data', 'anomalous', 'p2_from_t0.json'), 'w'), indent=1)
