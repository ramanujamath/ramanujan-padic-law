"""(17,6,72): degeneracy relations from more levels L (multiples of 6), each mapping to the phantom levels
M in {1,2,3,4} (tau -> d tau, dM | L) and pushed to X_0(6) (tau -> e tau, 6e | L).  Tests whether the Scholl
components Delta_{u+}, Delta_{u+} -+ Delta_{u-} of the poles lie in the span of the relations."""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import importlib.util
spec = importlib.util.spec_from_file_location('mr', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'families_motz_relations.py'))
mr = importlib.util.module_from_spec(spec); spec.loader.exec_module(mr)
def lowers(L):
    out = []
    for M in (1, 2, 3, 4):
        for d in range(1, L+1):
            if L % (d*M) == 0: out.append((M, d))
    return out
def ups(L): return [e for e in range(1, L+1) if L % (6*e) == 0]
Lmax = [int(a) for a in sys.argv[1].split(',')] if len(sys.argv) > 1 else [6, 12, 18, 24, 36]
Dmax = int(sys.argv[2]) if len(sys.argv) > 2 else 384
up6, um6 = (6, 0, 1), (30, 24, 5)
Ls = [(L, ups(L), lowers(L)) for L in Lmax]
T0 = time.time()
pts, R, idx = mr.run2(6, Ls, [up6, um6], Dmax)
kp, km = mr.key(up6, 6), mr.key(um6, 6)
res = {nm: mr.in_span2(R, idx, t)[0] for nm, t in [('u+', {kp: 1}), ('u-', {km: 1}), ('u+ - u-', {kp: 1, km: -1}), ('u+ + u-', {kp: 1, km: 1})]}
r, n = mr.in_span2(R, idx, {kp: 1})[1:]
print(f'levels {Lmax}, |D| <= {Dmax}: {n} points, {len(R)} relations, rank {r}, corank {n-r}; in span: {res}; {round(time.time()-T0)} s', flush=True)
