import sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import l8_yhat_modp as M
from fractions import Fraction as Fr
from sympy.polys.matrices import DomainMatrix
from sympy import ZZ
D=M.D
def pieces(A,B,z,P):
    M.P=P; h=(P-1)//2; y=M.md(16*z); Wd=D(0,1)
    phi={-1:D(0),0:D(0)}; fac=D(1)
    for n in range(1,P):
        if n>1: fac=fac*(Wd+(n-1))/(n-1)
        phi[n]=(16*(Wd+(n-1))*(Wd+(n-1))*phi[n-2]+pow(-4,n-1,P)*fac)/((Wd+n)*(Wd+n))
    out={}
    for n in range(1,P):
        pre=D(1)
        for i in range(n): pre=pre*(Wd+(i-h))/(Wd+(1+i))
        inner=D(0); term=D(1)
        for j in range(0,P-n):
            if j>0: term=term*(Wd+(n-h+j-1))/j
            inner=inner+(Wd*B+(A+B*(n+j)))*term*pow(y,j,P)
        c=pow(pow(4,n,P),-1,P)*pow(y,n,P)*pow(2,-1,P)
        # derivative split
        dphi=phi[n].b*pre.a*inner.a; dpre=phi[n].a*pre.b*inner.a; dinn=phi[n].a*pre.a*inner.b
        key=('lo' if n<=h else 'hi')+('odd' if n%2 else 'even')
        for nm,v in (('phi',dphi),('pre',dpre),('inn',dinn)):
            out[(key,nm)]=(out.get((key,nm),0)+c*v)%P
    return out
def q(l,P): return ((pow(l,P-1,P*P)-1)//P)%P
def L2(t,P): t=M.md(t); return sum(pow(t,k,P)*pow(k*k,-1,P) for k in range(1,P))%P
def euler(N):
    row=[1];A=[1]
    for n in range(1,N+1):
        new=[0]
        for x in reversed(row): new.append(new[-1]+x)
        row=new;A.append(row[-1])
    return [((-1)**(n//2))*A[n] if n%2==0 else 0 for n in range(N+1)]
EU=euler(400)
primes=[p for p in M.primes(13,330) if p not in (5,7)]
def feats(P):
    q2,q3=q(2,P),q(3,P); chi=1 if P%4==1 else -1; l3=pow(3,(P-1)//2,P); l3=1 if l3==1 else -1
    base=[1,q2,q3,q2*q2,q2*q3,q3*q3,L2(Fr(-1,3),P),L2(Fr(1,4),P),chi*EU[P-3]]
    return [x%P for x in base]+[(l3*x)%P for x in base]
names=['1','q2','q3','q2^2','q2q3','q3^2','Li(-1/3)','Li(1/4)','chiE']
names=names+['(3/p)'+n for n in names]
data={p:(pieces(1,6,Fr(1,64),p),feats(p)) for p in primes}
keys=sorted(data[primes[0]][0].keys())
def findrel(vals):
    m=len(names)+1; K=10**12
    rows=[]
    for i in range(m):
        r=[0]*m; r[i]=1
        r+= [K*vals[p][i] for p in primes]
        rows.append(r)
    for j,p in enumerate(primes):
        r=[0]*m+[0]*len(primes); r[m+j]=K*p; rows.append(r)
    Mx=DomainMatrix([[ZZ(x) for x in r] for r in rows],(len(rows),len(rows[0])),ZZ).lll()
    best=None
    for r in Mx.to_Matrix().tolist():
        if all(x==0 for x in r[m:]) and r[0]!=0:
            if best is None or max(map(abs,r[:m]))<max(map(abs,best[:m])): best=r[:m]
    return best
groups={'total':keys}
for k in keys: groups[str(k)]=[k]
groups['lo']=[k for k in keys if k[0].startswith('lo')]; groups['hi']=[k for k in keys if k[0].startswith('hi')]
groups['odd']=[k for k in keys if 'odd' in k[0]]; groups['even']=[k for k in keys if 'even' in k[0]]
for g,ks in groups.items():
    vals={p:[sum(data[p][0][k] for k in ks)%p]+data[p][1] for p in primes}
    r=findrel(vals)
    if r and max(map(abs,r))<10**5:
        print(g, '=', ' + '.join(f"{Fr(-c,r[0])}*{n}" for c,n in zip(r[1:],names) if c))
    else: print(g,': no small relation', None if not r else max(map(abs,r)))
