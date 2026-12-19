"""Cooper 7 deformed Lucas congruence (lem:interpCo, prop:L1vCo). Usage: python3 scripts/rho_outside_cooper.py"""
import sympy as sp
from fractions import Fraction as Fr
from math import comb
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

a,b,c,d=13,4,-27,3
def H(n,s=1): return sum(Fr(1,j**s) for j in range(1,n+1))
def T(n,lam):
    t=[Fr(0)]*3
    for k in range(n+1):
        fac=[(n+k,1+lam,1),(2*n-k,2-lam,1),(k,lam,-3),(n-k,1-lam,-3)]
        A=sum(e*eps*H(m) for m,eps,e in fac); B=-sum(e*eps*eps*H(m,2) for m,eps,e in fac)/2
        w=comb(n,k)**2*comb(n+k,k)*comb(2*n-k,n)
        t=[x+y for x,y in zip(t,[w,w*A,w*(A*A/2+B)])]
    return t
r=deform(a,b,c,d,31,1)
print('interp r=(10T^{1/2}-3T^0)/7, n<=30:',all([(10*x-3*y)/7 for x,y in zip(T(n,Fr(1,2)),T(n,Fr(0)))]==r[n] for n in range(31)))
n,k=sp.symbols('n k')
Qp=sp.sympify(open(__import__('os').path.join(__import__('os').path.dirname(__file__),'..','data','anomalous','outside','rho','cooper7_zeilberger_Q.txt')).read())
R=Qp/(n**3*(n+1-k)**3*(n+k)*(2*n-k))
F1=(n+k+1)*(2*n-k+2)*(2*n-k+1)/(n+1-k)**3      # F(n+1,k)/F(n,k)
Fm=(n-k)**3/((n+k)*(2*n-k)*(2*n-k-1))          # F(n-1,k)/F
Fk=(n+k+1)*(n-k)**3/((k+1)**3*(2*n-k))         # F(n,k+1)/F
lhs=(n+1)**3*F1-(2*n+1)*(13*n**2+13*n+4)-3*n*(3*n-1)*(3*n+1)*Fm
rhs=R.subs(k,k+1)*Fk-R
print('certificate identity:',sp.simplify(sp.together(lhs-rhs))==0)
def md(x,M): return x.numerator*pow(x.denominator,-1,M)%M
def deform_shift(N,shift,sc):
    out=[[Fr(1),Fr(0),Fr(0)]]; rm=[Fr(0)]*3
    for nn in range(N-1):
        w=[Fr(nn)+shift,Fr(sc),Fr(0)]; w2=vmul(w,w)
        B_=vmul([2*w[0]+1,2*w[1],0],[a*w2[0]+a*w[0]+b,a*w2[1]+a*w[1],a*w2[2]])
        C_=vmul(w,[c*w2[0]+d,c*w2[1],c*w2[2]]); w1=[w[0]+1,w[1],0]; den=vmul(vmul(w1,w1),w1)
        num=[x-y for x,y in zip(vmul(B_,out[-1]),vmul(C_,rm))]; rm=out[-1]; out.append(vmul(num,vinv(den)))
    return out
ok1=ok2=ok3=True
for p in (11,13,17):
    rv=deform(a,b,c,d,8,1); rp=deform(a,b,c,d,7*p,p)
    s=[0,1]
    for nn in range(1,p-1): s.append(((2*nn+1)*(a*nn*nn+a*nn+b)*s[nn]-nn*(c*nn*nn+d)*s[nn-1])*pow((nn+1)**3,-1,p)%p)
    # (2): r_{p-1}(p mu) = -p(2+3mu) mod p^2, mu = v: r_{p-1}(pv)
    t=rp[p-1]
    if md(t[0]+2*p,p*p) or md(t[1]+3*p,p*p) or md(t[2],p*p): ok2=False
    for m in range(1,7):
        if any(md(x-y,p**3) for x,y in zip(rp[m*p],rv[m])): ok1=False
        rs=deform_shift(p,Fr(p*m),p)
        y=[Fr(m-1),Fr(1),Fr(0)]; gam=vmul([y[0]+1,1,0],[3*y[0]+2,3,0]); gam=[x/2 for x in gam]
        for kk in range(p):
            main=vmul(rv[m],rs[kk]); corr=[6*p*p*s[kk]*x for x in vmul(gam,rv[m-1])]
            if any(md(x-y-z,p**3) for x,y,z in zip(rp[m*p+kk],main,corr)): ok3=False
print('(1) r_{mp}(pv)=r_m(v) mod p^3, m<=6, p=11,13,17:',ok1)
print('(2) r_{p-1}(pv)=-p(2+3v) mod p^2:',ok2)
print('(3) main congruence with 6 p^2 s_k gamma, gamma=(y+1)(3y+2)/2:',ok3)
