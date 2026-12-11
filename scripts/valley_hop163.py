"""Basin hopping along the near-solution valley at d = 163.

At d = 163 the near-solutions lie on a nearly flat valley: the Jacobian has ~7 singular values below 1e-16
(cond ~ 1e27), and LM stops at local minima of |F| (1e-17..1e-26) on it.  A genuine section is an exact
zero on the valley.  This script starts from a dumped candidate, repeatedly perturbs along the
small-singular-value directions (right singular vectors) with random sizes, re-minimises at high
precision, and keeps the lower minimum (greedy, with occasional acceptance of slightly worse ones).

Usage: FIXCK=1 python3 valley_hop163.py dumpfile start_id [steps] [seed]
"""
import os, sys, time, json, random
os.environ['FIXCK'] = '1'
import mpmath as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import refine163_worker as W


def main():
    path, sid = sys.argv[1], sys.argv[2]
    steps = int(sys.argv[3]) if len(sys.argv) > 3 else 500
    random.seed(int(sys.argv[4]) if len(sys.argv) > 4 else 1)
    dps = int(os.environ.get('DPS', '60'))
    f, J, vars_, sc, n, g = W.build(163, -1)
    line = [l for l in open(path).read().splitlines() if l.split()[0] == sid][0]
    x0 = [mp.mpf(v) for v in line.split()[2:]]
    x, res = W.refine(f, J, x0, dps=dps, iters=150)
    best_x, best = x, res
    cur_x, cur = x, res
    print(f'start {sid}: {mp.nstr(res, 4)}', flush=True)
    t0 = time.time()
    for it in range(steps):
        mp.mp.dps = dps
        Jx = mp.matrix(J(list(cur_x)))
        U, S, V = mp.svd_r(Jx)
        nv = len(S)
        small = [i for i in range(nv) if S[i] < mp.mpf('1e-12')] or [nv - 1]
        step = mp.matrix(nv, 1)
        size = mp.mpf(10) ** random.uniform(-4, -0.5)
        for i in small:
            c = random.gauss(0, 1)
            for a in range(nv): step[a] += c * V[i, a]
        step = step * (size / mp.norm(step))
        xt = [cur_x[a] + step[a] for a in range(nv)]
        x, res = W.refine(f, J, xt, dps=dps, iters=120)
        tag = ''
        T = float(os.environ.get('TEMP', '1.0'))     # Metropolis on log10 residual: walk the valley
        if res < cur or random.random() < float(mp.exp(-(mp.log10(res) - mp.log10(cur)) / T)):
            cur_x, cur = x, res; tag = ' acc'
        if res < best:
            best_x, best = x, res; tag += ' *'
        print(f'  hop {it}: size {mp.nstr(size, 2)} -> {mp.nstr(res, 4)}  cur {mp.nstr(cur, 3)} best {mp.nstr(best, 4)}{tag} ({time.time()-t0:.0f}s)', flush=True)
        if best < mp.mpf(10) ** -40:
            vals = {str(v): mp.nstr(best_x[i] * sc[i], 50) for i, v in enumerate(vars_)}
            print('GENUINE', json.dumps(vals), flush=True)
            json.dump(vals, open('/root/genuine_d163_hop.json', 'w'))
            return


if __name__ == '__main__':
    main()
