"""Run scripts/c/lawdata on every series of scripts/anomalous_catalogue.py; output data/anomalous/NN.txt."""
import subprocess, sys, os, json
sys.path.insert(0, os.path.dirname(__file__))
from anomalous_catalogue import SERIES, rec_of
from concurrent.futures import ThreadPoolExecutor
here = os.path.dirname(os.path.abspath(__file__)); root = os.path.dirname(here)
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 4000
recs = {}
jobs = []
for i, (fam, z, A, B, D) in enumerate(SERIES):
    if fam not in recs: recs[fam] = rec_of(fam)
    Q = recs[fam]; J = len(Q) - 1
    args = [os.path.join(here, 'c', 'lawdata'), str(J)] + [str(c) for row in Q for c in row] + \
           [str(z.numerator), str(z.denominator), str(A), str(B), str(D), str(PMAX if abs(D) < 100 else min(PMAX, 2500))]
    jobs.append((i, args))
json.dump({k: v for k, v in recs.items()}, open(os.path.join(root, 'data', 'anomalous', 'recurrences.json'), 'w'), indent=1)
def run(job):
    i, args = job
    out = os.path.join(root, 'data', 'anomalous', f'{i:02d}.txt')
    with open(out, 'w') as f: subprocess.run(args, stdout=f, check=True)
    return i
with ThreadPoolExecutor(2) as ex:
    for i in ex.map(run, jobs): print(i, end=' ', flush=True)
print()
