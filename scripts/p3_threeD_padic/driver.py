"""Run run_local.py for every admissible p < PMAX of the five series, at every prime l >= 5 prime to den(z) where the
Eisenstein side or the closed form is nonzero (and l = q_F), skipping pairs already in padic_local_terms.jsonl."""
import os, sys, json, runpy, subprocess
from fractions import Fraction as Fr
from sympy import factorint
HERE = os.path.dirname(os.path.abspath(__file__))
G = runpy.run_path(os.path.join(HERE, 'gz_formula.py'), run_name='lib')
DD = os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD')
QF = {'-1/108': 7, '1/324': 5, '-1/2700': 19, '-1/24300': 31, '1/39204': 17}
done = set()
fn = os.path.join(DD, 'padic_local_terms.jsonl')
if os.path.exists(fn):
    for line in open(fn): r = json.loads(line); done.add((r['z'], r['p'], r['l']))
PMAX = int(sys.argv[1]); zs = sys.argv[2:] or list(G["E"]["SER"])
ONLY = [int(a) for a in os.environ.get("ONLYP", "").split(",") if a]
for z in zs:
    den = set(factorint(Fr(z).denominator))
    for p in [q for q in G["E"]["admissible"](z, PMAX) if not ONLY or q in ONLY]:
        ls = sorted((set(G["E"]["pred"](z, p)) | set(G["Phi"](z, p)) | ({QF[z]} if QF[z] % 3 == 2 or p < 20 else set())) - den)
        ls = [l for l in ls if (z, p, l) not in done]
        if not ls: continue
        prec = int(max(1200, 12 * p ** 1.75 + 400)); lprec = max(400, 15 * p)
        print(z, p, ls, flush=True)
        subprocess.run([sys.executable, os.path.join(HERE, 'run_local.py'), z, str(p), str(prec), str(lprec)] + [str(l) for l in ls])
