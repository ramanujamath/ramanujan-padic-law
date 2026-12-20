"""(17,6,72): the Franel logarithm sum is determined by u_p, u_2p, u_3p modulo p^4.
P(x) = sum_{r<p} C(x,r)(-1/8)^r f_r is a polynomial with p-integral coefficients p_k, and sum_{0<r<p} f_r/(r 8^r) = -p_1.
With P(jp) = 8^{-jp} u_{jp} - sum_{p<=r<=jp} C(jp,r)(-1/8)^r f_r exactly, p p_1 == (-11 + 18P(p) - 9P(2p) + 2P(3p))/6 mod p^4.
Prints the p-adic valuation of sum f_r/(r 8^r) + p_1 computed this way (>= 3 means the link holds mod p^3)."""
from fractions import Fraction as Fr
from math import comb
import sympy as sp
def vp(x,p):
    if x==0: return 99
    n,d=x.numerator,x.denominator; v=0
    while n%p==0: n//=p; v+=1
    while d%p==0: d//=p; v-=1
    return v
for p in (17,19,23):
    f=lambda r: sum(comb(r,s)**3 for s in range(r+1))
    u=[1,6]
    for n in range(2,3*p+1): u.append(((17*n*n-17*n+6)*u[-1]-72*(n-1)**2*u[-2])//(n*n))
    P=lambda j: Fr(u[j*p],8**(j*p))-sum(Fr(comb(j*p,r)*(-1)**r*f(r),8**r) for r in range(p,j*p+1))
    p1=(-11+18*P(1)-9*P(2)+2*P(3))/(6*p)
    S=sum(Fr(f(r),r*8**r) for r in range(1,p))
    print(p,'v(sum f_r/(r 8^r) + p1) =',vp(S+p1,p))
