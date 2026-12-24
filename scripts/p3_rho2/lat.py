"""Generic machinery: lattice Z_2^4 with integral forms q1 = v^T M1 v/2, q2 = v^T M2 v/2 (u-coordinates).
hist(M1,M2,n): histogram of (q1,q2) mod 2^n.  zint(H,d,weightfun): sum over shells of box(Phi_0) * I(k,m) * weight."""
import numpy as np
from fractions import Fraction as Fr
def v2(x):
    x=int(x)
    if x==0: return 10**6
    k=0
    while x%2==0: x//=2; k+=1
    return k
def hist(M1,M2,n):
    M1=[[int(x) for x in r] for r in M1]; M2=[[int(x) for x in r] for r in M2]
    N=2**n; R=np.arange(N,dtype=np.int64)
    x3,x4=[t.ravel() for t in np.meshgrid(R,R,indexing='ij')]
    H=np.zeros((N,N),dtype=np.int64)
    def qf(M,v):
        s=0
        for i in range(4):
            for j in range(4):
                if M[i][j]: s=s+M[i][j]*v[i]*v[j]
        return s
    for x1 in range(N):
        for x2 in range(N):
            v=[x1,x2,x3,x4]
            np.add.at(H,((qf(M1,v)//2)%N,(qf(M2,v)//2)%N),1)
    return H
def Ifun(d):
    def I(k,m):
        if d==3:
            if k==0: return -0.5 if m>=0 else 4.0**m
            if m>-k: return 4.0**-k
            if m<-k: return 4.0**m
            return -2.0**(-2*k+1)
        else:
            if k==0: return -0.5 if m>=0 else -2.0**(2*m+1)
            if m>=-k: return 4.0**-k
            return -2.0**(2*m+1)
    return I
def Lfun(d):
    od=v2(d)
    def L(k,m):
        lxx=-(2+2*m+od)/2
        if k==0: oN=od+2*m
        else:
            o1=-2*k; o2=od+2*m
            oN=min(o1,o2) if o1!=o2 else o1+1
        return lxx-max(0,-oN)
    return L
def zint(Hn,d,n,weight=lambda k,m:1.0):
    I=Ifun(d)
    def box(k,l): return 2.0**(k+l)*Hn[::2**k, ::2**l].sum()
    tot=0.0
    for k in range(0,n+1):
        def Bk(l): return box(k,l)-(box(k-1,l) if k>0 else 0.0)
        s=sum(2.0**(-m-1)*I(k,m)*weight(k,m) for m in range(0,80))
        tot+=Bk(0)*s
        for l in range(1,n+1): tot+=(Bk(l)-Bk(l-1))*I(k,-l)*weight(k,-l)
    return tot
