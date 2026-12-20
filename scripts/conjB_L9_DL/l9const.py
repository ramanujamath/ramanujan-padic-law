from fractions import Fraction as Fr
from math import factorial
from sympy import bernoulli, primerange
from ps import vp
def md(x,p): x=Fr(x); return x.numerator*pow(x.denominator,-1,p)%p
def H(n,k=1,skip=None): return sum((Fr(1,i**k) for i in range(1,n+1) if not (skip and i%skip==0)),Fr(0))
def consts(p):
    b=lambda r: Fr(factorial(3*r),factorial(r)**3*27**r)
    A={k:Fr(0) for k in ('A0','A1','A2','A11','A12','A22','A3','A4')}; Bc={k:Fr(0) for k in ('B0','B1','B2')}; C0=Fr(0)
    for r in range(1,p):
        w=b(r)/r
        if 3*r<p:
            h1=H(3*r-1); h2=H(r)
            A['A0']+=w; A['A1']+=w*h1; A['A2']+=w*h2; A['A11']+=w*h1*h1; A['A12']+=w*h1*h2; A['A22']+=w*h2*h2
            A['A3']+=w*H(3*r-1,2); A['A4']+=w*H(r,2)
        elif 3*r<2*p:
            ww=w/p; Bc['B0']+=ww; Bc['B1']+=ww*H(3*r-1,1,p); Bc['B2']+=ww*H(r)
        else: C0+=w/p**2
    d=dict(A); d.update(Bc); d['C0']=C0
    return d
out={}
import sys
for p in primerange(int(sys.argv[1]),int(sys.argv[2])):
    d=consts(p); B=Fr(str(bernoulli(p-3))); Q=Fr(3**(p-1)-1,p)
    W=2*d['A0']*Q-2*d['A1']+2*d['A2']-2*d['B0']-3*Q*Q
    w1=W/p
    C1=d['A0']*Q*Q-d['A11']+2*d['A12']-d['A22']+d['A3']-d['A4']/3-2*d['B1']+2*d['B2']-d['C0']-(-Fr(16,27)*B+2*Q**3)
    C2=d['A1']*Q-d['A11']/2+d['A22']/2+d['A3']/2+d['A4']/6-d['B2']+d['C0']-w1/2-(-Fr(11,27)*B+Q**3)
    C3=d['A2']*Q-d['A12']+d['A22']+d['A4']/3-d['B2']+3*B
    R0=d["A0"]-3*Q
    print(p,p%3,"W",vp(W,p)>=1,"C1",vp(C1,p)>=1,"C2",vp(C2,p)>=1,"C3",vp(C3,p)>=1,"R0",vp(R0,p)>=1,flush=True)
