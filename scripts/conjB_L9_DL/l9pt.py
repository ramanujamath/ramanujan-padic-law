from fractions import Fraction as Fr
from math import factorial
from sympy import bernoulli
from ps import vp
import sys
def md(x,p): x=Fr(x); return x.numerator*pow(x.denominator,-1,p)%p
def ydata(M):
    f=lambda k: Fr((-1)**(k-1)*3**k,k); y=[Fr(0)]*(M+1)
    for k in range(1,M+1): y[k]=(f(k)-27*(k-1)*(k-2)*(y[k-3] if k>=3 else 0))/Fr(k*k)
    return y
phi=lambda t:t**3-t
for p in map(int,sys.argv[1:]):
    y=ydata((p-1)*p+1); B=Fr(str(bernoulli(p-3))); Q=Fr(3**(p-1)-1,p)
    yt=lambda k: y[k]/Fr(3)**k
    Jg=lambda J: 1-p**3*B/3*(phi(3*J)/3-phi(J))
    row=[]
    for k in range(1,p):
        d=p**3*yt(k*p)*(1+p*Q)**k-yt(k)*Jg(Fr(k,3))
        g=Fr((-1)**(k//3)*factorial(k),factorial(k//3)**3*3**k) if k%3==0 else 0
        row.append(vp(d-Fr(26,81)*p**3*B*(g-(-1)**k),p)>=4)
    print(p,'(Y_p) for 1<=k<p:',all(row),flush=True)
