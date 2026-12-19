"""Deformed recurrence solutions and Gamma germs (finite-product normalisation)."""
"""First row of Phi = U(x) Delta U(x^p)^{-1} for the outside families, from the deformed
recurrence (Prop. rhored(1)), and tests of (rho) and the Kedlaya-Tuitman degree shape."""
import sys
from fractions import Fraction as Fr
FAMS={'Franel4':(6,2,-64,4,Fr(1,4),3,10),'Cooper7':(13,4,-27,3,Fr(1,3),2,7),'AZ':(14,6,192,-12,Fr(1,4),3,18)}
def vmul(A,B): return [sum(A[i]*B[k-i] for i in range(k+1)) for k in range(3)]
def vinv(A):
    a0=A[0]; i0=1/a0; b1=-A[1]*i0*i0; b2=-(A[2]*i0+A[1]*b1)*i0
    return [i0,b1,b2]
def deform(a,b,c,d,N,s):  # r_n(s*v) mod v^3, n<=N
    r=[[Fr(1),Fr(0),Fr(0)]]; rm=[Fr(0)]*3
    for n in range(N):
        w=[Fr(n),Fr(s),Fr(0)]  # n + s v
        w2=vmul(w,w); 
        B=vmul([2*w[0]+1,2*w[1],0],[a*w2[0]+a*w[0]+b, a*w2[1]+a*w[1], a*w2[2]])
        C=vmul(w,[c*w2[0]+d,c*w2[1],c*w2[2]])
        w1=[w[0]+1,w[1],0]; den=vmul(vmul(w1,w1),w1)
        num=[x-y for x,y in zip(vmul(B,r[-1]),vmul(C,rm))]
        rm=r[-1]; r.append(vmul(num,vinv(den)))
    return r

from fractions import Fraction as Fr
from math import factorial
a,b,c,d=14,6,192,-12
def H(n,s=1): return sum(Fr(1,j**s) for j in range(1,n+1))
# germ of Gamma(m+1+eps z) for any integer m: returns (order, [c0,c1,c2]) with Gamma = z^order * (c0 + c1 z + c2 z^2 + ...)
# Using finite-product normalization: for m>=0 Gamma(m+1+eps z)/Gamma(1+eps z) = prod_{i<=m}(i+eps z)
# for m<0: Gamma(m+1+eps z) = Gamma(1+eps z)/prod_{i=m+1}^{0}(i+eps z) ; factor i=0 gives 1/(eps z)
# Common factor Gamma(1+eps z): exp(-gamma eps z + zeta2 eps^2 z^2/2...) -> drop if sum of e*eps = 0 and track sum e*eps^2 (uniform factor)
def gser(m,eps):
    eps=Fr(eps)
    if m>=0:
        A=eps*H(m); B=-eps*eps*H(m,2)/2
        f=Fr(factorial(m)); return 0,[f,f*A,f*(A*A/2+B)]
    j=-m-1  # Gamma(-j+eps z): = Gamma(1+eps z)/ (eps z * prod_{i=1}^{j} (-i+eps z))
    # 1/prod_{i=1..j}(-i+eps z) = (-1)^j/j! * prod 1/(1 - eps z/i) = (-1)^j/j! exp(eps z H_j + eps^2 z^2 H2_j/2)
    A=eps*H(j); B=eps*eps*H(j,2)/2
    f=Fr((-1)**j,factorial(j))/eps
    return -1,[f,f*A,f*(A*A/2+B)]
def mul(x,y): return [x[0]*y[0],x[0]*y[1]+x[1]*y[0],x[0]*y[2]+x[1]*y[1]+x[2]*y[0]]
def inv(x): 
    i0=1/x[0]; return [i0,-x[1]*i0*i0,(x[1]*x[1]-x[0]*x[2])*i0**3]
def gq(num,den):
    # num, den: lists of (m,eps); returns series mod z^3 (order must end >=0)
    o=0; s=[Fr(1),Fr(0),Fr(0)]
    for m,eps in num:
        oo,ss=gser(m,eps); o+=oo; s=mul(s,ss)
    for m,eps in den:
        oo,ss=gser(m,eps); o-=oo; s=mul(s,inv(ss))
    if o<0: raise Exception('pole')
    if o>=3: return [Fr(0)]*3
    return [Fr(0)]*o+s[:3-o]
