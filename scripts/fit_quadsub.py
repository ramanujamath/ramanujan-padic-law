"""p^2 term in terms of the QUADRATIC subfields of the multiquadratic field F = Q(t0, sqrt D).
Features: Fermat quotients q_p(l), l | 6zAB; and for every quadratic subfield Q(sqrt m) of F and every generator g of
its (S-)unit group (fundamental unit + bnfsunit generators, S = primes | 6zAB) the 'imaginary log' b with
g^{p^2-1} = 1 + p(a + b sqrt m) mod p^2.   Fit on p < ~1500, validate on the rest."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_quartic import *

def quad_gens(m, S):
    f = pari(f'x^2-({m})')
    bnf = pari.bnfinit(f, 1)
    fu = [pari.lift(u) for u in pari('(b)->b.fu')(bnf)]
    su = pari.bnfsunit(bnf, pari('(b,S)->concat(vector(#S,i,idealprimedec(b,S[i])))')(bnf, pari(str(S))))
    sg = [pari.lift(g) for g in su[0]]
    return f, fu, sg

def blog_feat(f, g, p):
    fp = pari.Mod(1, p * p) * f
    den = int(pari.denominator(pari.content(g)))
    if den % p == 0: return None
    h = pari.lift(pari.Mod(pari.Mod(1, p * p) * g, fp) ** (p * p - 1))
    a0 = int(pari.lift(pari.polcoef(h, 0))) - 1; a1 = int(pari.lift(pari.polcoef(h, 1)))
    if a0 % p or a1 % p: return None
    return (a1 // p) % p

def subfields_m(i):
    fam, z, A, B, D = SERIES[i]
    S = sorted(set(sp.primefactors(abs(z.numerator * z.denominator * A * B) * 6)))
    if FAMILIES[fam][0] == 'cb':
        f, bnf, units, sunits = gens(t0_poly(i), S, D)
        ms = sorted({int(pari.coredisc(pari.nfdisc(s[0]))) for s in pari.nfsubfields(f, 2)})
    else:
        ms = [D]
    return S, [int(pari.core(m)) for m in ms]

def fit(i, extra_m=(), NF=520, NFIT=None):
    fam, z, A, B, D = SERIES[i]
    S, ms = subfields_m(i)
    ms = sorted(set(ms) | set(extra_m))
    gl = []; names = []
    for m in ms:
        f, fu, sg = quad_gens(m, S)
        for k, g in enumerate(fu): gl.append((f, g)); names.append(f'unit[{m}]={g}')
        for k, g in enumerate(sg): gl.append((f, g)); names.append(f'sunit[{m}]={g}')
    names = [f'q{l}' for l in S] + names
    rows = []; F = []
    for p, r in p2_rows(i):
        if p < 100: continue
        fe = [blog_feat(f, g, p) for f, g in gl]
        if any(x is None for x in fe): continue
        rows.append((p, r)); F.append([fq(l, p) for l in S] + fe)
        if len(rows) >= NF: break
    nf = len(F[0])
    feats = [[row[j] for row in F] for j in range(nf)]
    fitn = NFIT or min(max(nf + 60, 150), len(rows) - 80)
    sol = lll_fit(rows[:fitn], [x[:fitn] for x in feats])
    if not sol: return dict(i=i, status='no sol', nf=nf, ms=ms)
    b = min(sol, key=lambda v: max(abs(x) for x in v))
    okv = badv = 0
    for j in range(fitn, len(rows)):
        p = rows[j][0]
        if b[-1] % p == 0: continue
        val = sum(b[k] * feats[k][j] for k in range(nf)) * pow(b[-1], -1, p) % p
        okv += val == rows[j][1] % p; badv += val != rows[j][1] % p
    terms = {names[k]: str(Fr(b[k], b[-1])) for k in range(nf) if b[k]}
    return dict(i=i, fam=fam, z=str(z), A=A, B=B, D=D, ms=ms, S=S, nf=nf, nrows=len(rows), fitn=fitn,
                heldout=f'{okv}/{okv + badv}', height=max(map(abs, b)), terms=terms)

if __name__ == '__main__':
    out = []
    path = os.environ.get('QS_OUT') or os.path.join(ROOT, 'data', 'anomalous', 'fit_quadsub.json')
    for i in map(int, sys.argv[1:]):
        try: r = fit(i)
        except Exception as e: r = dict(i=i, status='error ' + repr(e)[:300])
        out.append(r); print(json.dumps(r), flush=True)
        json.dump(out, open(path, 'w'), indent=1)
