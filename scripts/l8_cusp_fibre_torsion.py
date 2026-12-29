# L8 version (2026-12-29): widths 5, 10, 40 of Gamma0(8) cap Gamma(5) (and 20).
# Torsion of H^3 of the standard cusp fibre F_c (width w) of the Kuga--Sato threefold: Lemma lem:torsW(d).
# E_2^{1,2} of the Mayer--Vietoris spectral sequence = coker( sum_v Pic(S_v) -> sum_edges Z ).
# Unimodular sparse elimination (pivots +-1), then Smith form of what is left. Run: sage -python a2_cusp_fibre_torsion.py
# E_1^{0,2} -> E_1^{1,2} of the weight spectral sequence of the cusp fibre F_c (width w):
# components S_v (v in (Z/w)^2) = toric dP6 with rays +-(1,0),+-(1,1),+-(0,1); double curves = edges of the standard triangulation.
from sage.all import *
rays=[(1,0),(1,1),(0,1),(-1,0),(-1,-1),(0,-1)]
def inter(i,j):
    if i==j: return -1
    if (i-j)%6 in (1,5): return 1
    return 0
pos=[(1,0),(0,1),(1,1)]
def run(w):
    V=[(a,b) for a in range(w) for b in range(w)]; vi={v:i for i,v in enumerate(V)}
    E=[(v,d) for v in V for d in pos]; ei={e:i for i,e in enumerate(E)}
    rows={}
    for v in V:
        for i,r in enumerate(rays):
            row=6*vi[v]+i; R=rows.setdefault(row,{})
            for j,s in enumerate(rays):
                x=inter(i,j)
                if x==0: continue
                if s in pos: e=(v,s); sg=1
                else: e=(((v[0]+s[0])%w,(v[1]+s[1])%w),(-s[0],-s[1])); sg=-1
                c=ei[e]; R[c]=R.get(c,0)+sg*x
                if R[c]==0: del R[c]
    cols={}
    for r,R in rows.items():
        for c,x in R.items(): cols.setdefault(c,set()).add(r)
    ncols=len(E); removed=0
    changed=True
    while changed:
        changed=False
        for r in list(rows.keys()):
            R=rows.get(r)
            if not R: rows.pop(r,None); continue
            piv=None
            for c,x in R.items():
                if abs(x)==1: piv=c; break
            if piv is None: continue
            # eliminate column piv from other rows using row r (row ops), then drop row r and column piv (unimodular)
            x0=R[piv]
            for r2 in list(cols[piv]):
                if r2==r: continue
                R2=rows[r2]; f=R2[piv]*x0  # since x0=+-1, R2 - f*R kills piv
                for c,x in R.items():
                    nv=R2.get(c,0)-f*x
                    if nv==0:
                        if c in R2: del R2[c]; cols[c].discard(r2)
                    else:
                        if c not in R2: cols.setdefault(c,set()).add(r2)
                        R2[c]=nv
            for c in R: cols[c].discard(r)
            del rows[r]; cols.pop(piv,None); ncols-=1; removed+=1; changed=True
    remcols=sorted(c for c in cols if cols[c]) ; 
    allcols=set(range(len(E)))-set()
    live=sorted(set(c for R in rows.values() for c in R))
    print('removed pivots',removed,'remaining rows',len(rows),'live cols',len(live),'total remaining cols',ncols)
    ci={c:i for i,c in enumerate(live)}
    M=matrix(ZZ,len(rows),len(live),{(i,ci[c]):x for i,R in enumerate(rows.values()) for c,x in R.items()})
    el=[x for x in M.elementary_divisors() if x not in (0,1)]
    print('w =',w,'free rank of coker',ncols-M.rank(),' torsion',el)
for w in [5,10,20,40]: run(w)
