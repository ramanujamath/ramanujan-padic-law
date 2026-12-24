import numpy as np, sys, cmath
from fractions import Fraction as Fr
from hist import forms
z=sys.argv[1]; M1,M2,d=forms(z); M2=[[int(x) for x in r] for r in M2]
e=int(sys.argv[2]) if len(sys.argv)>2 else 5
N=2**e; R=np.arange(N)
V=[t.ravel() for t in np.meshgrid(R,R,R,R,indexing='ij')]
def qf(M): return sum(M[i][j]*V[i]*V[j] for i in range(4) for j in range(4) if M[i][j])//2
Q1=qf(M1); Q2=qf(M2)
def toN(a):
    a=Fr(a); n,dd=a.numerator,a.denominator; k=0
    while dd%2==0: dd//=2;k+=1
    M=N*2**8
    val=(n*pow(dd,-1,M))%M   # a = val/2^k (2-adically)
    t=val*N
    assert t%(2**k)==0, (a,N)
    return (t//2**k)%N
def Phi0(a,b):
    ph=(Q1*toN(a)+Q2*toN(b))%N
    return np.exp(2j*np.pi*ph/N).mean()
# x = a + b sqrt d ; Mobius x' = x/(1+r x) ; need x' = a'+b' sqrt d
def mob(a,b,r):  # (a+b s)/(1+r a + r b s)
    c0=1+r*a; c1=r*b; den=c0*c0-d*c1*c1
    num0=a*c0-b*c1*d; num1=b*c0-a*c1
    return num0/den, num1/den, den  # den = N(1+rx)
def chi_abs(nrm):  # chi(j)|j|_F from N(j)
    k=0; x=Fr(nrm)
    nn,dd=x.numerator,x.denominator
    while nn%2==0: nn//=2;k+=1
    while dd%2==0: dd//=2;k-=1
    return (-1)**k*2.0**(-k)
import random
random.seed(1)
for r in (2,1):
    bad=0
    for _ in range(12):
        a=Fr(random.randrange(N),N//4); b=Fr(random.randrange(N),N//4)
        a2,b2,nj=mob(a,b,r)
        def dpow(x):
            dd=Fr(x).denominator;k=0
            while dd%2==0: dd//=2;k+=1
            return 2**k
        if dpow(a2)>N//2 or dpow(b2)>N//2: continue
        lhs=Phi0(a2,b2); rhs=chi_abs(nj)*Phi0(a,b)
        if abs(lhs-rhs)>1e-9: bad+=1
        print(r, a,b, '->',a2,b2, np.round(lhs,6), np.round(rhs,6))
    print('r=',r,'mismatches',bad)
