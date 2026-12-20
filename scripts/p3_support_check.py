"""Round 2 of the four-large-series thread: support of the validated p^3 fits.
For each series of data/anomalous/p3_status.json, read its validated fit and list the primes that occur in the fit's
features: l for q_l, the norms of alpha and 1 - alpha for every finite dilogarithm Li2(alpha) (rational x, or
alpha = (u + v sqrt m)/w in Q(sqrt m)). Compare with the primes of 6*den(z). Prints one line per series."""
import json, os, re, sys
from fractions import Fraction as Fr
import sympy as sp
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'scripts'))
from anomalous_catalogue import SERIES
def primes_of(x):
    x = Fr(x); return set(sp.primefactors(abs(x.numerator))) | set(sp.primefactors(x.denominator))
st = json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'p3_status.json')))
for r in st:
    i = r['i']; fam, z, A, B, D = SERIES[i]
    allowed = set(sp.primefactors(6 * z.denominator))
    src = os.path.join(ROOT, 'data', 'anomalous', r['src'])
    try: recs = json.load(open(src))
    except Exception as e: print(i, 'no src', r['src']); continue
    rec = [x for x in (recs if isinstance(recs, list) else [recs]) if x.get('i') == i]
    if not rec or 'fit' not in rec[-1]: print(i, 'no fit in', r['src']); continue
    rec = rec[-1]; m = rec.get('m'); used = set()
    for k in rec['fit']:
        for l in re.findall(r'(?<![A-Za-z])q(\d+)', k): used.add(int(l))
        mm = re.search(r'Li2\(([^)]*)\)', k)
        if mm:
            try: x = Fr(mm.group(1)); used |= primes_of(x) | primes_of(1 - x)
            except Exception: pass
        mm = re.search(r'Li2[ab]?\((-?\d+), (-?\d+), (\d+)\)', k)
        if mm and m:
            u, v, w = map(int, mm.groups())
            n1 = Fr(u * u - m * v * v, w * w); n2 = Fr((w - u) ** 2 - m * v * v, w * w)
            used |= primes_of(n1) | primes_of(n2)
    extra = sorted(used - allowed)
    print(i, fam.split()[0], str(z), 'k:', r['kind'], '| 6den(z):', sorted(allowed), '| used:', sorted(used), '| outside:', extra or '-', '| held', r.get('heldout'))
