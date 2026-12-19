from fractions import Fraction as Fr
from math import comb
import sys
# c_{n,j}(v) mod v^3 as list of 3 Fractions, with v replaced by sc*v
def binser(alpha0,alpha1,n):
    # coefficients of (1-y)^(alpha0+alpha1 v) as list over k<=n of [c0,c1,c2] (mod v^3), alpha0 integer, alpha1 rational
    out=[]; cur=[Fr(1),Fr(0),Fr(0)]
    out.append(cur[:])
    for k in range(1,n+1):
        # multiply by -(alpha - (k-1))/k
        a0=Fr(alpha0-(k-1)); a1=Fr(alpha1)
        nc=[-(a0*cur[0])/k, -(a0*cur[1]+a1*cur[0])/k, -(a0*cur[2]+a1*cur[1])/k]
        cur=nc; out.append(cur[:])
    return out
def vm(a,b): return [a[0]*b[0],a[0]*b[1]+a[1]*b[0],a[0]*b[2]+a[1]*b[1]+a[2]*b[0]]
def c(n,j,sc):
    Nn=n-j
    if Nn<0: return [Fr(0)]*3
    A=binser(2*j-n-1,sc,Nn)                 # (1-t)^(2j+v-n-1)
    B=binser(-2*j-1,-2*sc,Nn)               # (1-3t)^(-2j-1-2v): coeff * 3^k
    tot=[Fr(0)]*3
    def coefN(N):
        s=[Fr(0)]*3
        for i in range(N+1):
            x=vm(A[i],[y*3**(N-i) for y in B[N-i]])
            s=[p+q for p,q in zip(s,x)]
        return s
    x=coefN(Nn); y=coefN(Nn-1) if Nn>=1 else [Fr(0)]*3
    tot=[p-2*q for p,q in zip(x,y)]
    f=(-1)**j*4**(n-j)
    return [f*z for z in tot]
def vp(x,p):
    if x==0: return 99
    k=0; num,den=x.numerator,x.denominator
    while num%p==0: num//=p;k+=1
    while den%p==0: den//=p;k-=1
    return k
if __name__=='__main__':
    for p in (7,11):
        for m in (1,2,3):
            row=[]
            for J in range(0,m*p+1):
                cc=c(m*p,J,p); i,s=divmod(J,p)
                if s==0:
                    cm=c(m,i,1); d=[x-y for x,y in zip(cc,cm)]
                    row.append(('i=%d'%i, min(vp(x,p) for x in d)))
                else:
                    row.append(min(vp(x,p) for x in cc))
            print(p,m,row)
