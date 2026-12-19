"""Finite colored MZVs of level 4: zeta(s;e) = sum_{p>k1>...>kd>0} prod i^{e_j k_j}/k_j^{s_j}, e_j in Z/4.
Relations: reversal, stuffle (linear), linear shuffle (Singer-Zhao Thm 3.3). Linear algebra over F_P, P=1 mod 4."""
import itertools
from collections import defaultdict
N=4
# ---------- words ----------
# stuffle word: tuple of (s,e).  shuffle word: tuple of letters, letter 0 = x_0, ('x',a) = x_{i^a}
def comps(w):
    if w==0: yield (); return
    for a in range(1,w+1):
        for r in comps(w-a): yield (a,)+r
def all_zeta(w):
    for c in comps(w):
        for e in itertools.product(range(N),repeat=len(c)):
            yield tuple(zip(c,e))
def stuffle(u,v):
    """u,v stuffle words -> dict word->coeff"""
    if not u: return {v:1}
    if not v: return {u:1}
    out=defaultdict(int)
    (s,a),U=u[0],u[1:]; (t,b),V=v[0],v[1:]
    for w,c in stuffle(U,v).items(): out[((s,a),)+w]+=c
    for w,c in stuffle(u,V).items(): out[((t,b),)+w]+=c
    for w,c in stuffle(U,V).items(): out[((s+t,(a+b)%N),)+w]+=c
    return out
def shuffle(u,v):
    if not u: return {v:1}
    if not v: return {u:1}
    out=defaultdict(int)
    for w,c in shuffle(u[1:],v).items(): out[(u[0],)+w]+=c
    for w,c in shuffle(u,v[1:]).items(): out[(v[0],)+w]+=c
    return out
def sh_to_st(w):
    """shuffle word (letters: None for x0, int a for x_{i^a}) -> stuffle word via q"""
    res=[]; s=1; prev=0
    for L in w:
        if L is None: s+=1
        else:
            res.append((s,(L-prev)%N)); prev=L; s=1
    assert s==1, "word ends with x0"
    return tuple(res)
def st_to_sh(z):
    w=[]; prev=0
    for (s,e) in z:
        a=(prev+e)%N; w+= [None]*(s-1)+[a]; prev=a
    return tuple(w)
def lvl1_words(w):
    for c in comps(w):
        yield tuple(sum(([None]*(s-1)+[0] for s in c),[]))
def tau(u):
    # u level-1 shuffle word -> (sign, word)
    z=sh_to_st(u); c=[s for s,e in z]
    sign=(-1)**sum(c)
    return sign, st_to_sh(tuple((s,0) for s in reversed(c)))
def all_shwords(w):
    for z in all_zeta(w): yield st_to_sh(z)
# ---------- relations ----------
def reversal_rel(z, pmod4):
    """zeta(z) - (-1)^{|s|} prod eta_j^p zeta(reversed, inverted)"""
    s=sum(a for a,_ in z); ph=sum(e*pmod4 for _,e in z)%N
    zr=tuple((a,(-e)%N) for a,e in reversed(z))
    return {z:1, ('I',zr,ph):-(-1)**s}   # ('I',zr,ph): coefficient i^ph * zeta(zr)
def lin_shuffle_rels(w):
    rels=[]
    for wu in range(1,w):
        for u in lvl1_words(wu):
            for v in all_shwords(w-wu):
                r=defaultdict(int)
                for ww,c in shuffle(u,v).items(): r[sh_to_st(ww)]+=c
                sg,tu=tau(u); r[sh_to_st(tu+v)]-=sg
                rels.append(dict(r))
    return rels
# ---------- numerics in F_p[i] ----------
def gmul(a,b,p): return ((a[0]*b[0]-a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p)
IP=[(1,0),(0,1),(-1,0),(0,-1)]
_zcache={}
def zval(z,p):
    key=(z,p)
    if key in _zcache: return _zcache[key]
    inv=[0]+[pow(k,-1,p) for k in range(1,p)]
    # inner-most first: acc[k] = sum over k_d<...  ; iterate from last index
    d=len(z)
    acc=[(1,0)]*p  # acc[k] = value of tail sum with all indices < k  (empty tail =1)
    for j in range(d-1,-1,-1):
        s,e=z[j]; new=[(0,0)]*(p+1); run=(0,0)
        for k in range(1,p):
            new[k]=run
            c=pow(inv[k],s,p); ie=IP[(e*k)%4]
            t=gmul(gmul(ie,(c,0),p),acc[k],p)
            run=((run[0]+t[0])%p,(run[1]+t[1])%p)
        new[p]=run
        acc=new
        if j==0: val=run
    _zcache[key]=val
    return val
def relval(r,p):
    tot=(0,0)
    for k,c in r.items():
        if isinstance(k,tuple) and k and k[0]=='I':
            _,zz,ph=k; v=gmul(IP[ph%4],zval(zz,p),p)
        else: v=zval(k,p)
        tot=((tot[0]+c*v[0])%p,(tot[1]+c*v[1])%p)
    return tot
