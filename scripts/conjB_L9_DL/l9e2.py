from l9T import *
from sympy import bernoulli
import sympy as sp, sys
from math import comb
def md(x,p): x=Fr(x); return x.numerator*pow(x.denominator,-1,p)%p
def ydata(M):
    f=lambda k: Fr((-1)**(k-1)*3**k,k); y=[Fr(0)]*(M+1)
    for k in range(1,M+1): y[k]=(f(k)-27*(k-1)*(k-2)*(y[k-3] if k>=3 else 0))/Fr(k*k)
    return y
for p in map(int,sys.argv[1:]):
    pr=sp.Poly(predicted(p).subs(v_,0),X_,J_)
    Pi=lambda x,j: (lambda val: Fr(int(sp.numer(val)),int(sp.denom(val))))(pr.as_expr().subs({X_:x,J_:sp.Rational(j.numerator,j.denominator)}))
    y=ydata((p-1)*p); B=Fr(str(bernoulli(p-3))); worst=99
    gt=lambda k: Fr((-1)**(k//3)*factorial(k),factorial(k//3)**3*3**k) if k%3==0 else Fr(0)
    for m in range(1,p):
        for c in range(3):
            cc=(c*p)%3
            act=p**3*sum(comb(m*p,k)*3**(m*p-k)*y[k] for k in range(cc,m*p+1,3))
            tgt=sum(comb(m,k)*3**(m-k)*y[k]*Pi(m-k,Fr(k,3)) for k in range(c,m+1,3))
            ext=Fr(26,81)*p**3*B*sum(comb(m,k)*3**m*(gt(k)-(-1)**k) for k in range(c,m+1,3))
            worst=min(worst,vp(act-tgt-ext,p))
    print(p,'per-class residual minus transform of (26/81)p^3B(g~_k-(-1)^k): min valuation',worst,flush=True)
