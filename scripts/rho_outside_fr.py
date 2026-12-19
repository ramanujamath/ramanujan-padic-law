"""Franel^4 deformed Lucas congruence (prop:L1vFr, lem:interpFr): checks the
interpolation r_n = (6T^{1/2}-T^0)/5 mod v^3, the Zeilberger certificate, and the
main congruence for m<=6 at p=7,11,13. Usage: python3 scripts/rho_outside_fr.py"""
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

import sympy as sp
from fractions import Fraction as Fr
from math import comb
def H(n,s=1): return sum(Fr(1,j**s) for j in range(1,n+1))
def T(n,lam):
    tot=[Fr(0)]*3
    for k in range(n+1):
        A=H(n)-lam*H(k)-(1-lam)*H(n-k); B=-H(n,2)+lam**2*H(k,2)+(1-lam)**2*H(n-k,2)
        c=4*A; d=2*B; e=[Fr(1),c,c*c/2+d]; w=comb(n,k)**4
        tot=[x+w*y for x,y in zip(tot,e)]
    return tot
a,b,c,d=6,2,-64,4
r=deform(a,b,c,d,31,1)
print('interp n<=30:',all([Fr(6,5)*x-Fr(1,5)*y for x,y in zip(T(n,Fr(1,2)),T(n,Fr(0)))]==r[n] for n in range(31)))
# (a) certificate check
n,k=sp.symbols('n k')
Q1=sp.sympify(open(__import__('os').path.join(__import__('os').path.dirname(__file__),'..','data','anomalous','outside','rho','franel4_zeilberger_Q.txt')).read())/k**4
R=k**4*sp.expand(Q1)/(n**3*(n+1-k)**4)
# ratios: F(n+1,k)/F = ((n+1)/(n+1-k))^4 ; F(n-1,k)/F = ((n-k)/n)^4 ; F(n,k+1)/F=((n-k)/(k+1))^4
lhs=(n+1)**3*((n+1)/(n+1-k))**4-2*(2*n+1)*(3*n**2+3*n+1)-4*n*(4*n-1)*(4*n+1)*((n-k)/n)**4
rhs=R.subs(k,k+1)*((n-k)/(k+1))**4-R
print('certificate identity:',sp.simplify(sp.together(lhs-rhs))==0)
# (d) main congruence m<=6
def md(x,M): return x.numerator*pow(x.denominator,-1,M)%M
ok=True
for p in (7,11,13):
    rv=deform(a,b,c,d,7,1); rp=deform(a,b,c,d,7*p,p)
    s=[0,1]
    for nn in range(1,p-1): s.append(((2*nn+1)*(a*nn*nn+a*nn+b)*s[nn]-nn*(c*nn*nn+d)*s[nn-1])*pow((nn+1)**3,-1,p)%p)
    for m in range(1,7):
        if m>=p: break
        rk=deform(a,b,c,d,p,1)  # need r_k(p(m+v)): deformation with shift
        # r_k(p(m+v)) : recurrence with n -> n + p m + p v
        def deform_shift(N,shift,sc):
            out=[[Fr(1),Fr(0),Fr(0)]]; rm=[Fr(0)]*3
            for nn in range(N-1):
                w=[Fr(nn)+shift,Fr(sc),Fr(0)]; w2=vmul(w,w)
                B_=vmul([2*w[0]+1,2*w[1],0],[a*w2[0]+a*w[0]+b,a*w2[1]+a*w[1],a*w2[2]])
                C_=vmul(w,[c*w2[0]+d,c*w2[1],c*w2[2]]); w1=[w[0]+1,w[1],0]; den=vmul(vmul(w1,w1),w1)
                num=[x-y for x,y in zip(vmul(B_,out[-1]),vmul(C_,rm))]; rm=out[-1]; out.append(vmul(num,vinv(den)))
            return out
        rs=deform_shift(p,Fr(p*m),p)
        y=[Fr(m-1),Fr(1),Fr(0)]; gam=vmul([y[0]+1,1,0],[4*y[0]+3,4,0]); gam=[x/3 for x in gam]
        for kk in range(p):
            lhs=rp[m*p+kk]
            main=vmul(rv[m],rs[kk])
            corr=[12*p*p*s[kk]*x for x in vmul(gam,rv[m-1])]
            diff=[x-y-z for x,y,z in zip(lhs,main,corr)]
            if any(md(x,p**3) for x in diff): ok=False; print('fail',p,m,kk); break
print('main congruence m<=6, p=7,11,13:',ok)
