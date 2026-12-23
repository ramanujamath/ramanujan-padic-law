# Referee check (independent of a2_cusp_fibre_torsion.py, plain Python): H^3 torsion of the standard cusp fibre, Lemma lem:torsW(d).
# Usage: python3 referee_cusp_fibre_torsion.py 2 3 4 5 6 10 15 30   -> prints w (free rank, torsion invariants)
# Independent check of lem:torsW(d): coker( (+)_v Pic(S_v) -> (+)_edges Z ) for the standard cusp fibre of width w.
import sys
from math import gcd
def coker_invariants(rows, ncols):
    # rows: list of dict col->int (generators of the image). Returns invariant factors of Z^ncols / image.
    rows=[dict(r) for r in rows if r]
    alive=set(range(ncols)); free_rank_removed=0
    # unit-pivot elimination
    changed=True
    while changed:
        changed=False
        for i in range(len(rows)):
            R=rows[i]
            if not R: continue
            piv=next((c for c,x in R.items() if abs(x)==1), None)
            if piv is None: continue
            s=R[piv]
            for k in range(len(rows)):
                if k==i: continue
                S=rows[k]
                if piv in S:
                    f=S[piv]*s
                    for c,x in R.items():
                        y=S.get(c,0)-f*x
                        if y: S[c]=y
                        else: S.pop(c,None)
            rows[i]={}; alive.discard(piv); changed=True
    rows=[r for r in rows if r]
    cols=sorted(alive)
    M=[[r.get(c,0) for c in cols] for r in rows]
    # dense Smith form on the remainder
    m=len(M); n=len(cols); inv=[]
    A=[row[:] for row in M]
    t=0
    while True:
        # find nonzero min
        best=None
        for i in range(t,m):
            for j in range(t,n):
                if A[i][j] and (best is None or abs(A[i][j])<abs(A[best[0]][best[1]])): best=(i,j)
        if best is None: break
        i,j=best; A[t],A[i]=A[i],A[t]
        for row in A: row[t],row[j]=row[j],row[t]
        done=False
        while not done:
            done=True
            p=A[t][t]
            for i in range(t+1,m):
                q=A[i][t]//p
                if q:
                    A[i]=[a-q*b for a,b in zip(A[i],A[t])]
                if A[i][t]: done=False
            for j in range(t+1,n):
                q=A[t][j]//p
                if q:
                    for row in A: row[j]-=q*row[t]
                if A[t][j]: done=False
            if not done:
                best=None
                for i in range(t,m):
                    for j in (t,):
                        pass
                # move smallest nonzero in row t/col t to pivot
                cand=[(abs(A[i][t]),i,t) for i in range(t,m) if A[i][t]]+[(abs(A[t][j]),t,j) for j in range(t,n) if A[t][j]]
                _,i,j=min(cand); A[t],A[i]=A[i],A[t]
                for row in A: row[t],row[j]=row[j],row[t]
            else:
                # divisibility fix
                bad=None
                for i in range(t+1,m):
                    for j in range(t+1,n):
                        if A[i][j]%p: bad=(i,j);break
                    if bad: break
                if bad:
                    A[t]=[a+b for a,b in zip(A[t],A[bad[0]])]; done=False
        inv.append(abs(A[t][t])); t+=1
    free=len(cols)-len(inv)
    return free,[d for d in inv if d!=1]
rays=[(1,0),(1,1),(0,1),(-1,0),(-1,-1),(0,-1)]
def run(w):
    V=[(a,b) for a in range(w) for b in range(w)]
    edges={}
    def edge(v,d):
        u=((v[0]+d[0])%w,(v[1]+d[1])%w)
        if d in [(1,0),(1,1),(0,1)]: key=(v,d); sign=1
        else: key=(u,(-d[0],-d[1])); sign=-1
        if key not in edges: edges[key]=len(edges)
        return edges[key],sign
    for v in V:
        for d in rays: edge(v,d)
    rows=[]
    for v in V:
        for i in range(6):   # generator D_i of Pic(S_v)
            R={}
            for j in range(6):  # degree on boundary curve D_j
                x=-1 if i==j else (1 if (i-j)%6 in (1,5) else 0)
                if x==0: continue
                e,s=edge(v,rays[j]); R[e]=R.get(e,0)+s*x
                if R[e]==0: del R[e]
            rows.append(R)
    return coker_invariants(rows,len(edges))
for w in map(int,sys.argv[1:]):
    print(w, run(w)); sys.stdout.flush()
