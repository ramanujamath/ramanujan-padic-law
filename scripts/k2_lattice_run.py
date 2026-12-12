"""Driver: lattice-index elimination from S = {Nv < Q1} downward, for Q(sqrt(-d)).
usage: python k2_lattice_run.py d hcl Q1|tate_log out.json
Starting set S: either {v : Nv < Q1}, or the "FINAL S" line of a k2_tate.c log.
The caller must certify separately (k2_tate.c) that K_2 O_F lies in K_2^S F.
"""
import sys, json, time
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import k2_lattice as KL

d, hcl, src, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
if src.isdigit():
    Q1 = int(src); start = None
else:
    import re
    line = [l for l in open(src) if l.startswith("FINAL S:")][0]
    start = [tuple(map(int, m)) for m in re.findall(r"\[(\d+),(\d+),(\d+)\]", line)]
    Q1 = max((p * p if t == 2 else p) for (p, r, t) in start) + 1
import os
Bmax = min(max(60 * Q1, 40000), int(os.environ.get('K2BMAX', str(10**12))))
F = KL.Field(d, hcl, max(Q1, 200), 4 * Bmax + 10)
els = KL.element_list(F, Bmax)
if start is None:
    S = set(i for i, (p, r, t, n) in enumerate(F.ideals) if n < Q1)
else:
    S = set(F.idx[(p, r)] for (p, r, t) in start)
print("start |S| =", len(S), "Bmax =", Bmax, "elements", len(els), flush=True)
log = []
t0 = time.time()
for npass in range(1, 6):
    changed = False
    asc = os.environ.get('K2ORDER') == 'asc'
    for iv in sorted(S, key=lambda i: ((F.ideals[i][3] if asc else -F.ideals[i][3]), i)):
        p, r, t, q = F.ideals[iv]
        if t == 3 or q <= int(os.environ.get('K2PROTECT', '0')):
            continue     # ramified primes and the generating set A stay (S' must generate Cl)
        maxS = max(F.ideals[k][3] for k in S if k != iv)
        B = Bmax if os.environ.get('K2BFULL') else min(Bmax, max(60 * q, 40000, 4 * maxS))
        ok, info = KL.try_remove(F, iv, S - {iv}, els, B=B)
        if ok:
            S.discard(iv); changed = True
        log.append(dict(npass=npass, p=p, r=r, type=t, norm=q, removed=ok, info=info, B=B))
        print(f"pass {npass} {q:6d} p={p} r={r} t={t} {'REMOVED' if ok else 'KEPT'} {info} B={B} [{time.time()-t0:.0f}s]", flush=True)
    if not changed:
        break
final = sorted(F.ideals[i] for i in S)
print("FINAL", final, flush=True)
json.dump(dict(d=d, Q1=Q1, start=start, log=log, final=[list(x) for x in final]), open(out, 'w'), indent=1)
