"""Round 16 experiment: do the truncated log-solution sums T_j = sum_{k<p}(A+Bk)F_j[k]z^k (j=1,2), alone, satisfy a
Conjecture-B-shaped law mod p (L(3-p,chi), B_{p-3}, Fermat-quotient quadratics; *_dilog adds finite dilogs)? Result: no
(L8 at 1/64 and L9 at -1/54: no low-height fit, 0 held-out primes), so the p^3 term is not carried termwise."""
import sys, json; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import SERIES, load, lll_fit
from fit_p3log import qlog
from fractions import Fraction as Fr
from sympy import bernoulli
import re
TRI={'6A':(7,2,-8),'(10,3,9)':(10,3,9),'L5':(11,3,-1),'L8':(12,4,32),'(17,6,72)':(17,6,72),'L9':(9,3,27),'Leg (32':(32,12,256),'Leg (54':(54,21,729)}
def tri(fam):
    for k,v in TRI.items():
        if fam.startswith(k): return v
def Fj(a,b,c,p):
    # r_k(v) mod p in (Z/p)[v]/v^3, k<p
    def mul(x,y): return [(x[0]*y[0])%p,(x[0]*y[1]+x[1]*y[0])%p,(x[0]*y[2]+x[1]*y[1]+x[2]*y[0])%p]
    def inv(x):
        i0=pow(x[0],-1,p); i1=(-x[1]*i0*i0)%p; i2=(-(x[2]*i0+x[1]*i1)*i0)%p; return [i0,i1,i2]
    r=[[1,0,0]]; rm=[0,0,0]
    for n in range(1,p):
        w=[n%p,1,0]; w1=[(n-1)%p,1,0]
        q=mul(w1,w1); q=[(a*q[i]+a*w1[i])%p for i in range(3)]; q[0]=(q[0]+b)%p
        t1=mul([(4*n-2)%p,4,0],q)
        s2=mul(w1,w1); s2=[4*x%p for x in s2]; s2[0]=(s2[0]-1)%p
        t2=[4*c*x%p for x in mul(w1,s2)]
        prev=r[-1]; prev2=r[-2] if n>=2 else [0,0,0]
        rhs=[(mul(t1,prev)[i]-mul(t2,prev2)[i])%p for i in range(3)]
        cube=mul(mul(w,w),w)
        r.append(mul(rhs,inv(cube)))
    return r
def run(i, pmin=200, pmax=900, nfit=70):
    fam,z,A,B,D=SERIES[i]; a,b,c=tri(fam)
    rows={}; feats={}
    data=[(p,ch,S,L) for (p,ch,S,L) in load(i) if pmin<=p<=pmax]
    Sset=sorted(set([2,3]+[l for l in [5,7] if (z.numerator*z.denominator*A*B)%l==0]))
    out={}
    tg={'T1':[], 'T2':[], 'T1k':[], 'T2k':[]}
    F={'chiL':[], 'L':[], 'B':[], 'chiB':[], 'one':[], 'chi':[]}
    for x in range(len(Sset)):
        for y in range(x,len(Sset)): F[f'q{Sset[x]}q{Sset[y]}']=[]; F[f'chiq{Sset[x]}q{Sset[y]}']=[]
    ps=[]
    for p,ch,S,L in data:
        if (z.denominator%p==0) or (z.numerator%p==0): continue
        zp=z.numerator*pow(z.denominator,-1,p)%p
        r=Fj(a,b,c,p)
        T1=T2=T1k=T2k=0; zk=1
        for k in range(p):
            wgt=(A+B*k)%p
            T1=(T1+wgt*r[k][1]*zk)%p; T2=(T2+wgt*r[k][2]*zk)%p
            T1k=(T1k+wgt*k*r[k][1]*zk)%p; T2k=(T2k+wgt*k*r[k][2]*zk)%p
            zk=zk*zp%p
        ps.append(p)
        for nm,v in (('T1',T1),('T2',T2),('T1k',T1k),('T2k',T2k)): tg[nm].append((p,v))
        Bp=Fr(bernoulli(p-3)); Bm=Bp.numerator*pow(Bp.denominator,-1,p)%p
        F['chiL'].append(ch*L%p); F['L'].append(L%p); F['B'].append(Bm); F['chiB'].append(ch*Bm%p); F['one'].append(1); F['chi'].append(ch%p)
        qs={l:qlog(l,0,1,2,p)[0]%p for l in Sset}
        for x in range(len(Sset)):
            for y in range(x,len(Sset)):
                v=qs[Sset[x]]*qs[Sset[y]]%p; F[f'q{Sset[x]}q{Sset[y]}'].append(v); F[f'chiq{Sset[x]}q{Sset[y]}'].append(ch*v%p)
    names=list(F)
    res={}
    for nm,rows in tg.items():
        fitrows=rows[:nfit]; sol=lll_fit(fitrows,[F[n][:nfit] for n in names])
        if not sol: res[nm]='no fit'; continue
        bvec=min(sol,key=lambda v:max(abs(x) for x in v))
        # validate on the rest
        okc=0; tot=0
        for idx in range(nfit,len(rows)):
            p,v=rows[idx]; s=sum(bvec[j]*F[n][idx] for j,n in enumerate(names)); tot+=1
            okc+= (s - bvec[-1]*v) % p == 0
        res[nm]=dict(height=max(map(abs,bvec)), held=f'{okc}/{tot}', fit={n:str(Fr(bvec[j],bvec[-1])) for j,n in enumerate(names) if bvec[j]})
    return fam,str(z),res
if __name__=='__main__':
    for i in map(int,sys.argv[1:]):
        print(i, json.dumps(run(i)), flush=True)
