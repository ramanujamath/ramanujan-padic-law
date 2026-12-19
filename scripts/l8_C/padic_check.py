import sys; sys.path.insert(0,'.')
from padic import *
import sympy as sp
def num_atoms(p,pm,k=3):
    m=p**k
    inv=[0]+[pow(j,-1,m) for j in range(1,p)]
    IP=[(1,0),(0,1),(m-1,0),(0,m-1)]
    def mul(a,b): return ((a[0]*b[0]-a[1]*b[1])%m,(a[0]*b[1]+a[1]*b[0])%m)
    cache={}
    def X(z):
        if z in cache: return cache[z]
        d=len(z); acc=[(1,0)]*p
        for j in range(d-1,-1,-1):
            s,e=z[j]; new=[(0,0)]*(p+1); run=(0,0)
            for kk in range(1,p):
                new[kk]=run
                t=mul(mul(IP[(e*kk)%4],(pow(inv[kk],s,m),0)),acc[kk]); run=((run[0]+t[0])%m,(run[1]+t[1])%m)
            new[p]=run; acc=new
        cache[z]=run; return run
    Qv=((pow(2,p-1,p**(k+1))-1)//p)%m
    E1=int(sp.euler(p-3)); E2=int(sp.euler(2*p-4))
    Ev=E1%m; e1=((E2-E1)//p)%m
    cv=cvals(pm)
    def cK(g): 
        g=g if isinstance(g,tuple) else G(g)
        return ((g[0].numerator*pow(g[0].denominator,-1,m))%m,(g[1].numerator*pow(g[1].denominator,-1,m))%m)
    def Z(e):
        x=X(((1,e),)); c=mul(cK(cv[e]),(Qv,0)); d=((x[0]-c[0])%m,(x[1]-c[1])%m)
        assert d[0]%p==0 and d[1]%p==0, ('Z not div',e)
        return (d[0]//p%(m),d[1]//p%m)
    def val(a):
        t=a[0]
        if t=='X': return X(a[1])
        if t=='Q': return (Qv,0)
        if t=='Q2': return (Qv*Qv%m,0)
        if t=='Q3': return (Qv**3%m,0)
        if t=='E': return (Ev,0)
        if t=='e1': return (e1,0)
        if t=='Z': return Z(a[1])
        if t=='QZ': return mul((Qv,0),Z(a[1]))
        if t=='QX': return mul((Qv,0),X(a[1]))
    return val,cK,mul,m
def check(rel,p,pm):
    val,cK,mul,m=num_atoms(p,pm)
    mod=p**rel.k
    tot=(0,0)
    for a,c,n in rel.terms:
        v=mul(cK(c),val(a)); f=p**n
        tot=((tot[0]+f*v[0])%m,(tot[1]+f*v[1])%m)
    return tot[0]%mod==0 and tot[1]%mod==0
if __name__=='__main__':
    for pm,p in ((1,13),(1,17),(3,11),(3,19)):
        rels=build_rels(pm)
        bad={}
        for r in rels:
            if r.name.startswith('old') or r.name=='hr': continue
            if not check(r,p,pm): bad[r.name]=bad.get(r.name,0)+1
        print(pm,p,'bad:',bad, flush=True)
