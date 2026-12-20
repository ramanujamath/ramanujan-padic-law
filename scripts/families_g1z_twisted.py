"""Step (B) of (G1_z) for the ten family series whose fitted W_z lies in a REAL quadratic field F = Q(sqrt m)
(five of L8, five of (17,6,72); data/anomalous/fit_quadsub_all.json), as in Proposition prop:Btwist for (10,3,9).

The local formula is the one of Propositions prop:Blocfam (good primes l | den(z)) and prop:Bl23fam (l = 2, 3 for
(17,6,72)); nothing in it depends on the sign of m.  This driver reuses scripts/families_g1z_local.py and
scripts/families_level_primes.py unchanged: it hands them the ten series in their input format, with the minus part
of W_z at each split prime l written as one element pi_l of norm +-l (class number 1 for all ten fields), so that
their comparison  c_l * sqrt(m) == (1/2)(v_l - v_l')(W_z)  is the twisted (B) of prop:Btwist(b), with sqrt(m) read in Q_l
at the place of pi_l.  At inert or ramified l the scripts check c_l == 0 (Lemma lem:kummertw(b) forces it).

Usage: python3 scripts/families_g1z_twisted.py  (cypari2, mpmath; about ten minutes)
  -> data/anomalous/families/g1z_twisted/{inputs,local_terms,level_primes,summary}.json
"""
import os, sys, json, importlib.util
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, '..')
OUT = os.path.join(ROOT, 'data', 'anomalous', 'families', 'g1z_twisted')
FAMS = ('L8', '(17,6,72)')
NX = {'L8': 8, '(17,6,72)': 6}


def load(name, fn):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fn)); m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m); return m


def build_inputs(pari):
    recs = json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_quadsub_all.json')))
    out = []
    for e in recs:
        fam = e['fam'].split()[0]
        if fam not in FAMS: continue
        terms = e['terms']; m = int(list(terms)[0].split('[')[1].split(']')[0])
        assert all(int(k.split('[')[1].split(']')[0]) == m for k in terms)
        K = pari(f'bnfinit(x^2-({m}),1)'); assert int(pari(f'{K}.no')) == 1
        z = Fr(e['z'])
        coef = {}; info = {}
        for l in sorted(set(int(p) for p in pari(f'factor({abs(z.denominator) * NX[fam] * m})[,1]~'))):
            dec = pari(f'idealprimedec({K},{l})')
            if len(dec) != 2: info[str(l)] = 'ramified' if int(dec[0][2]) == 2 else 'inert'; continue
            P0, P1 = dec[0], dec[1]
            V = Fr(0)
            for t, c in terms.items():
                a = pari(t.split('=')[1].replace('x', 'X')).subst('X', pari(f'Mod(x,x^2-({m}))'))
                V += Fr(c) * Fr(int(pari.idealval(K, a, P0)) - int(pari.idealval(K, a, P1)), 2)
            g = pari(f'bnfisprincipal({K},{P0})')[1]            # generator of P0
            pi = pari(f'nfbasistoalg({K},{g})'); pl = pari.lift(pi)
            u, v = pari.polcoef(pl, 0), pari.polcoef(pl, 1); w = pari.denominator(pari([u, v]))
            u, v, w = int(u * w), int(v * w), int(w)
            assert abs(int(pari.norm(pi))) == l
            info[str(l)] = {'split': True, 'pi': f'({u}+{v}*sqrt({m}))/{w}', '(1/2)(v_l-v_l\')(W_z)': str(V)}
            if V: coef[f'b{l}^1[{u},{v},{w}]'] = str(2 * V)       # the scripts predict coef*e/2 = V
        # the scripts read m off D (m = D/4 if 4 | D else D); pass a D with that property, keep D_z separately
        Dm = 4 * m if m % 4 in (2, 3) else m
        out.append({'i': e['i'], 'fam': e['fam'], 'z': e['z'], 'A': e['A'], 'B': e['B'], 'D': Dm, 'D_z': e['D'],
                    'm': m, 'status': '1/1', 'coef': coef, 'W_z_terms': terms, 'primes': info})
    return out


def robust_root(newton, pari, terms=800):
    """The n-th root of r == 1 used by families_level_primes.py.  In a ramified degree-8 extension of Q_2 PARI's
    inversion in Q_2[y]/(h) can fail at working precision; then use the binomial series (1+x)^(1/n), which converges
    since ord(x) > 0 and binom(1/n, k) is l-integral (l = 2, n = 3)."""
    def root(r, n, its=12):
        try: return newton(r, n, its)
        except Exception:
            x = r - 1; f = r ** 0; term = r ** 0; c = pari(1)
            for k in range(1, terms):
                c = c * (pari(1) / n - (k - 1)) / k; term = term * x; f = f + c * term
            return f
    return root


class Shim:
    def __init__(self, recs): self.recs = recs
    def load(self, fh):
        name = getattr(fh, 'name', '')
        if name.endswith('fit_cm.json'): return self.recs
        return json.load(fh)
    def dump(self, *a, **k): return json.dump(*a, **k)


def main():
    F = load('fam', 'families_g1z_local.py')
    recs = build_inputs(F.pari)
    os.makedirs(OUT, exist_ok=True)
    json.dump(recs, open(os.path.join(OUT, 'inputs.json'), 'w'), indent=1)
    for r in recs: print(r['fam'], r['z'], 'm', r['m'], r['primes'], flush=True)
    which = sys.argv[1:] or ['good', 'level', 'summary']
    if 'good' in which:
        F.json = Shim(recs); F.OUT = OUT
        F.main(only=list(FAMS))          # writes local_terms_L8_(17,6,72).json
    if 'level' in which:
        L = load('lev', 'families_level_primes.py')
        L.F.json = Shim(recs); L.json = Shim(recs); L.OUT = OUT
        L.root_one = robust_root(L.root_one, L.pari)
        L.run(['(17,6,72)'])            # writes level_primes_(17,6,72).json
    if 'summary' in which or 'level' in which:
        summary(recs)


def summary(recs):
    """Collect the local terms: every computed value must match, and the nonzero ones are listed."""
    rows, n, ok = [], 0, 0
    for fn in ('local_terms_L8_(17,6,72).json', 'level_primes_(17,6,72).json'):
        path = os.path.join(OUT, fn)
        if not os.path.exists(path): continue
        for s in json.load(open(path))['series']:
            for l, ents in s['ells'].items():
                for e in ents:
                    n += 1; ok += bool(e['match'])
                    rows.append({'fam': s.get('fam'), 'z': s['z'], 'l': l, 'deg_h': e['deg_h'],
                                 'value': e.get('c_l*sqrt(m)', e.get('c_l')), 'pred': e.get('pred'), 'match': e['match']})
    out = {'computed': n, 'matching': ok, 'series': [{k: r[k] for k in ('fam', 'z', 'm', 'D_z', 'W_z_terms', 'primes')} for r in recs],
           'values': rows}
    json.dump(out, open(os.path.join(OUT, 'summary.json'), 'w'), indent=1)
    print('local terms matching the fitted W_z:', ok, 'of', n, flush=True)


if __name__ == '__main__':
    main()
