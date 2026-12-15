# S_p = sum_{k<p} a_k E_p(k) for 6A (sign -) ; compare E_p(k) with ideal (A/alpha)(alpha+beta k) w0^k  mod p^4
import sys
from fractions import Fraction as Fr
from math import comb
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import SERIES
from sympy import sqrt_mod, isprime
i=int(sys.argv[1]); fam,z,A,B,D=SERIES[i]; sg=-1 if fam.startswith('6A') else 1
P=[int(x) for x in sys.argv[2:]]
for p in P:
    M=p**4
    zz=z.numerator*pow(z.denominator,-1,M)%M
    # w0: w/(1-sg*... ) : 6A x=w/(1-w)^2 -> z w^2 -(2z+1) w + z=0 ; (10,3,9): x=w/(1+w)^2 -> z w^2 + (2z-1) w + z = 0
    b=-(2*z+1) if sg==-1 else (2*z-1)
    disc=b*b-4*z*z  # rational
    dn=disc.numerator*disc.denominator
    r=sqrt_mod(dn % p, p)
    if r is None: print(p,'inert'); continue
    # hensel lift sqrt of dn mod p^4
    s=r
    for _ in range(4): s=(s-(s*s-dn)*pow(2*s,-1,M))%M
    sq=s*pow(disc.denominator,-1,M)%M
    for sgn in (1,-1):
        w=(-b.numerator*pow(b.denominator,-1,M)+sgn*sq)*pow(2*zz,-1,M)%M
        Q=(1+sg*w)%M  # Q(w)=1-w for 6A
        Qm=(1-sg*w)%M
        ratio=w*Q*pow(Qm,-1,M)%M
        al=(A*Q+B*ratio*sg)%M; be=B*ratio*Q*pow(w,-1,M)%M
        # apery
        a=[1,5]
        for n in range(1,p-1): a.append(((2*n+1)*(17*n*n+17*n+5)*a[n]-n**3*a[n-1])*pow((n+1)**3,-1,M)%M)
        Sp=0; out=[]
        Aal=A*pow(al,-1,M)%M
        for k in range(p):
            E=0
            for n in range(k,p):
                d=Fr((2*k+1)*comb(2*n,n-k),n+k+1)
                t=(A+B*n)*(sg**(n-k))*d.numerator*pow(d.denominator,-1,M)%M*pow(zz,n,M)
                E+=t
            E%=M
            ideal=Aal*(al+be*k)*pow(w,k,M)%M
            R=(E-ideal)%M
            Sp+=a[k]*E
            out.append(R)
        Sp%=M
        def v(x):
            if x%M==0: return 4
            c=0
            while x%p==0: x//=p;c+=1
            return c
        print(p,sgn,'Sp check v(Sp-A chi p)?', v((Sp)%M), [v(x) for x in out][:p])
