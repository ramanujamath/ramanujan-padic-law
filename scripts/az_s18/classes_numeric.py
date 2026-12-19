"""Numerical cross-check of the class constants (CRT over primes 101..137). Usage: python3 classes_numeric.py m"""
import os
from fractions import Fraction as Fr
from sympy.ntheory.modular import crt
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'interp.py')).read().split("if __name__")[0].replace("os.path.dirname(os.path.abspath(__file__))","os.path.dirname(os.path.abspath(__file__))"))
def md(x,M): return x.numerator*pow(x.denominator,-1,M)%M
def vp(x,p):
    if x==0: return 99
    k=0; nu,de=x.numerator,x.denominator
    while nu%p==0: nu//=p;k+=1
    while de%p==0: de//=p;k-=1
    return k
def ratrec(x,M):
    a0,a1=M,x%M; b0,b1=0,1
    while a1*a1*2>M:
        q=a0//a1; a0,a1=a1,a0-q*a1; b0,b1=b1,b0-q*b1
    return Fr(a1,b1)
def H2(p): return sum(pow(r*r,-1,p) for r in range(1,p//3+1))%p
def rangesig(p,rs):
    s=sum(pow(r*r,-1,p) for r in rs)%p; h=H2(p)
    for sig in (0,1,-1):
        if (s-sig*h)%p==0: return sig
    return None
PR=[101,103,107,109,113,127,131,137]
import sys
M=int(sys.argv[1])
res={}  # key -> list per prime of (const vec mod p, sig)
for p in PR:
    n=M*p
    groups={}
    for which,lam,wt in (('T',Fr(1,3),Fr(3,2)),('S',Fr(0),Fr(-1,3))):  # S has 2/3 factor and -1/2 weight -> -1/3
        kmax=n//3 if which=='T' else n
        for k in range(kmax+1):
            if k%p==0: continue
            j,r=divmod(k,p)
            key=(which,j,(2*r)//p,-(-3*r//p))
            t=tG(n,k,lam,p)
            assert all(vp(x,p)>=2 for x in t), (which,k,[vp(x,p) for x in t])
            vec=tuple(md(wt*x/p**2*r*r,p) for x in t)
            groups.setdefault(key,[]).append((r,vec))
    for key,lst in groups.items():
        vecs=set(v_ for _,v_ in lst)
        assert len(vecs)==1,(p,key)
        sig=rangesig(p,[r for r,_ in lst])
        res.setdefault(key,[]).append((p,list(vecs)[0],sig))
classes={}
for key,lst in sorted(res.items()):
    sigs=set(s for _,_,s in lst)
    ps=[q for q,_,_ in lst]
    vec=[]
    for i in range(3):
        x,Mo=crt(ps,[v_[i] for _,v_,_ in lst]); vec.append(ratrec(int(x),int(Mo)))
    classes[key]=(vec,sigs)
    print(key,'sig',sigs,'const',vec)
# combine: rest/(p^2 H2) = sum sig*const ; compare with 4*gamma(m-1+v)*r_{m-1}(v)
tot=[Fr(0)]*3
for key,(vec,sigs) in classes.items():
    s=list(sigs)[0]; tot=[a+s*b for a,b in zip(tot,vec)]
r=deform(a,b,c,d,8,1)
y=[Fr(M-1),Fr(1),Fr(0)]; gam=vmul([y[0]+1,Fr(1),Fr(0)],[4*y[0]+3,Fr(4),Fr(0)]); gam=[x/3 for x in gam]
target=[4*x for x in vmul(gam,r[M-1])]
print('m=%d total'%M,tot,' target',target, tot==target)
