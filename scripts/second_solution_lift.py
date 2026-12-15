import sys
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import SERIES
from math import comb
from anomaly_second_solution import zag
from sympy import primerange
i=int(sys.argv[1]); fam,z,A,B,D=SERIES[i]
a,b,c={'6A':(7,2,-8),'(10':(10,3,9)}[fam[:3] if fam.startswith('(10') else fam[:2]]
def v(x,p,M):
    x%=M
    if x==0: return 4
    k=0
    while x%p==0: x//=p;k+=1
    return k
from sympy import jacobi_symbol
for p in primerange(11,80):
    if z.denominator%p==0 or (A*B)%p==0: continue
    M=p**4
    zz=z.numerator*pow(z.denominator,-1,M)%M
    u=zag(a,b,c,p+1); vv=[comb(2*k,k)*u[k] for k in range(p)]
    Sp=sum((A+B*k)*vv[k]*pow(zz,k,M) for k in range(p))%M
    ch=jacobi_symbol(D% (4*p) if False else D,p) if D%4!=0 else jacobi_symbol(D//4,p)
    ch=int(jacobi_symbol(D,p)) if D%2 else ch
    s=[0,1]
    for k in range(2,p):
        m=k-1; s.append((2*(2*k-1)*(a*m*m+a*m+b)*s[k-1]-4*c*m*(4*m*m-1)*s[k-2])*pow(k**3,-1,M)%M)
    X=zz*sum((A+B*k)*s[k]*pow(zz,k,M) for k in range(p))%M
    res=[]
    for eps in (u[p-1]%M, 1 if u[p-1]%p==1 else -1):
        r=(Sp-A*ch*p-4*c*eps*X*p*p)%M
        res.append(v(r,p,M))
    print(p, ch, v((Sp-A*ch*p)%M,p,M), res)
