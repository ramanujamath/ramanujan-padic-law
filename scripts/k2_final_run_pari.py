"""Final stage driver: upper bound for #K_2 O_F from the final set S0 of k2_lattice_run.py.
usage: python k2_final_run.py d lattice.json B maxtriples out.json [X]
With X, the generator set is S' = S0 u {v : Nv <= X}; since K_2^{S0} lies in K_2^{S'},
the bound #K_2 O_F | #ker(tame | M') holds for S' as well (and M' is finite more often).
Finds exceptional S0-units x = a/c, 1 - x = b/c from integral S0-units a + b = c
(norm <= B), then evaluates k2_bound (k2_final.gp): #K_2 O_F <= #M / #tame(M).
"""
import sys, json, time, os
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import k2_lattice_pari as KL
import cypari2

d, src, B, maxT, out = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
J = json.load(open(src))
S0 = [tuple(x) for x in J['final']]
X = int(sys.argv[6]) if len(sys.argv) > 6 else 0
pmax = max([n for (p, r, t, n) in S0] + [X]) + 1
F = KL.Field(d, 1, max(pmax, 200), 8 * B + 10)
if X:
    S0 = sorted(set(S0) | set(tuple(x) for x in F.ideals if x[3] <= X), key=lambda x: (x[3], x[0], x[1]))
Sidx = set(F.idx[(p, r)] for (p, r, t, n) in S0)
els = [(a, b) for (N, a, b, v) in KL.element_list(F, B) if all(k in Sidx for k in v)]
E = els + [(-a, -b) for (a, b) in els]
Eset = set(E)
print(f"|S0| = {len(S0)}, smooth integral elements up to norm {B}: {len(els)}", flush=True)

def smooth(a, b):
    if (a, b) in Eset: return True
    if a == 0 and b == 0: return False
    v = F.valuation(a, b)
    return v is not None and all(k in Sidx for k in v)

T = []
t0 = time.time()
for i, a in enumerate(els):
    for bb in E:
        c = (a[0] + bb[0], a[1] + bb[1])
        if c == (0, 0) or c == a or c == bb: continue
        if smooth(*c):
            T.append((a, bb, c))
    if len(T) >= maxT: break
print(f"triples: {len(T)} ({time.time()-t0:.0f}s)", flush=True)

pari = cypari2.Pari()
pari.allocatemem(4 * 10**9)
pari(f'read("{here}/k2_final.gp")')
pari(f'bnf = bnfinit(y^2 + {d}, 1)')
# bnfinit is GRH-conditional until certified; bnfunits/bnfisunit rely on it.
cert = int(pari('bnfcertify(bnf)'))
print("bnfcertify:", cert, flush=True)
assert cert == 1
parts = []
for (p, r, t, n) in S0:
    if t == 1:
        parts.append(f'select(P->nfeltval(bnf,y-({r}),P)>=1, idealprimedec(bnf,{p}))[1]')
    else:
        parts.append(f'idealprimedec(bnf,{p})[1]')
pari('S0 = [' + ','.join(parts) + ']')
pari('T = List()')
for (a, b, c) in T:
    pari(f'listput(T, [{a[0]}+({a[1]})*y, {b[0]}+({b[1]})*y, {c[0]}+({c[1]})*y])')
t0 = time.time()
pari('K2_RELS_ONLY = 1')
res0 = pari('k2_bound(bnf, S0, Vec(T))')
ordIm, N, r = int(res0[1]), int(res0[4]), int(res0[5])
M = pari('K2_LAST[1]')
rows = [[int(M[i, j]) for j in range(N)] for i in range(len(T) + r + 1)]
print(f"relations built: {len(rows)} x {N} ({time.time()-t0:.0f}s)", flush=True)
# #M = [Z^N : R]: one nonsingular N x N minor (rows independent mod a prime) gives a
# multiple Dm of the index; then the index is |det mathnfmod(R, Dm)|.
import random
Pp = 2147483647
rng = random.Random(1)
perm = list(range(len(rows))); rng.shuffle(perm)
Mfull = pari.matrix(N, len(rows), [rows[perm[j]][i] for i in range(N) for j in range(len(rows))])
sub = pari.matindexrank(Mfull * pari.Mod(1, Pp))
rk = len(sub[1])
if rk < N:
    res = [0, ordIm, 0, rk, N, r]
else:
    piv = [perm[int(j) - 1] for j in sub[1]]
    Dm = abs(int(pari.matdet(pari.matrix(N, N, [rows[j][i] for j in piv for i in range(N)]))))
    print(f"minor det has {len(str(Dm))} digits", flush=True)
    cols = pari.matrix(N, len(rows), [rows[j][i] for i in range(N) for j in range(len(rows))])
    H = pari.mathnfmod(cols, Dm)
    ordM = abs(int(pari.matdet(H)))
    assert ordM % ordIm == 0
    res = [ordM, ordIm, ordM // ordIm, N, N, r]
print("orderM, orderImage, bound, rankM, N, r =", res, f"({time.time()-t0:.0f}s)", flush=True)
print("bound factorization:", pari.factor(res[2]) if res[2] else None)
json.dump(dict(d=d, bnfcertify=cert, S0=S0, X=X, B=B, ntriples=len(T), orderM=str(res[0]), orderImage=str(res[1]),
               bound=str(res[2]), rankM=res[3], N=res[4], r=res[5]), open(out, 'w'), indent=1)
