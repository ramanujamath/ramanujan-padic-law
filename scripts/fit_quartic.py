"""p^2 term against p-adic logs of S-units of the field F = Q(t0), where x(t0) = z for the C(2n,n)x(a,b,c) families
(x = t(1-at+ct^2)/(1-ct^2)^2).  For each generator g (fundamental units, S-unit generators, S = primes | 6zAB), the
four coordinates (in the power basis of F) of (g^N - 1)/p mod p, N = p^12 - 1, are used as features."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import *
from anomalous_catalogue import FAMILIES
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2 * 10 ** 9)
def t0_poly(i):
    fam, z, A, B, D = SERIES[i]; a, b, c = FAMILIES[fam][1]
    T = sp.symbols('T')
    P = sp.Poly(sp.expand(T * (1 - a * T + c * T ** 2) * z.denominator - z.numerator * (1 - c * T ** 2) ** 2), T)
    fac = sp.factor_list(P.as_expr())[1]
    # take the factor having the small real root
    best = None
    for f_, e in fac:
        rts = sp.Poly(f_, T).nroots(n=20)
        rr = min(abs(r) for r in rts)
        if best is None or rr < best[0]: best = (rr, f_)
    return sp.Poly(best[1], T)
def gens(fpoly, S, D=None):
    f = pari(str(fpoly.as_expr()).replace('T', 'x').replace('**', '^'))
    f = pari.polredbest(f)
    if D is not None:
        comp = pari.polcompositum(f, pari(f'x^2-({D})'))
        f = pari.polredbest(comp[len(comp) - 1])
    bnf = pari.bnfinit(f, 1)
    units = [pari.lift(u) for u in bnf.bnf_get_fu()] if hasattr(bnf, 'bnf_get_fu') else [pari.lift(u) for u in pari('(b)->b.fu')(bnf)]
    su = pari.bnfsunit(bnf, pari.idealprimedec(bnf, S[0]) if False else pari('(b,S)->concat(vector(#S,i,idealprimedec(b,S[i])))')(bnf, pari(str(S))))
    sunits = [pari.lift(pari.nfbasistoalg(bnf, g)) if False else pari.lift(g) for g in su[0]]
    return f, bnf, units, sunits
def features(f, gl, p):
    """for each g in gl: coordinates of (g^N - 1)/p mod p in basis 1,x,..,x^{d-1}"""
    d = int(pari.poldegree(f))
    fp = pari.Mod(1, p * p) * f
    out = []
    for g in gl:
        num = pari.numerator(g) if False else g
        den = pari.denominator(pari.content(g))
        if den % p == 0: return None
        gp = pari.Mod(pari.Mod(1, p * p) * g, fp)
        try: h = gp ** (p ** 12 - 1)
        except Exception: return None
        hl = pari.lift(pari.lift(h)) if False else pari.lift(h)
        coeffs = [int(pari.lift(pari.polcoef(hl, k))) for k in range(d)]
        coeffs[0] -= 1
        if any(c % p for c in coeffs): return None
        out.append([(c // p) % p for c in coeffs])
    return out
def fit(i, NF=520):
    fam, z, A, B, D = SERIES[i]
    S = sorted(set(sp.primefactors(abs(z.numerator * z.denominator * A * B) * 6)))
    fpoly = t0_poly(i)
    f, bnf, units, sunits = gens(fpoly, S, D)
    gl = units + sunits
    rows = []; F = []
    for p, r in p2_rows(i):
        if p < 200: continue
        if int(pari.poldisc(f)) % p == 0: continue
        fe = features(f, gl, p)
        if fe is None: continue
        rows.append((p, r)); F.append([c for g in fe for c in g])
        if len(rows) >= NF: break
    nf = len(F[0])
    feats = [[row[j] for row in F] for j in range(nf)]
    fitn = min(330, len(rows) - 80)
    sol = lll_fit(rows[:fitn], [f[:fitn] for f in feats])
    if not sol: return dict(i=i, status='no sol', nf=nf)
    b = min(sol, key=lambda v: max(abs(x) for x in v))
    okv = badv = 0
    for j in range(fitn, len(rows)):
        p = rows[j][0]
        if b[-1] % p == 0: continue
        val = sum(b[k] * feats[k][j] for k in range(nf)) * pow(b[-1], -1, p) % p
        if val == rows[j][1] % p: okv += 1
        else: badv += 1
    return dict(heldout=f'{okv}/{okv+badv}', i=i, fam=fam, z=str(z), D=D, deg=fpoly.degree(), nunits=len(units), nsunits=len(sunits), nf=nf,
                nrows=len(rows), height=max(map(abs, b)), coef=[str(Fr(c, b[-1])) for c in b[:-1]])
if __name__ == '__main__':
    out = []
    for i in map(int, sys.argv[1:]):
        try: r = fit(i)
        except Exception as e: r = dict(i=i, status='error ' + repr(e)[:200])
        out.append(r); print(json.dumps(r), flush=True)
        json.dump(out, open(os.path.join(ROOT, 'data', 'anomalous', 'fit_quartic.json'), 'w'), indent=1)
