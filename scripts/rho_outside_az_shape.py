"""AZ (14,6,192,-12): numerical shape of the deformed Lucas congruence (with alpha_p term). Usage: python3 scripts/rho_outside_az_shape.py"""
from fractions import Fraction as Fr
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

a,b,c,d=14,6,192,-12
def md(x,M): return x.numerator*pow(x.denominator,-1,M)%M
def deform_shift(N,shift,sc):
    out=[[Fr(1),Fr(0),Fr(0)]]; rm=[Fr(0)]*3
    for nn in range(N-1):
        w=[Fr(nn)+shift,Fr(sc),Fr(0)]; w2=vmul(w,w)
        B_=vmul([2*w[0]+1,2*w[1],0],[a*w2[0]+a*w[0]+b,a*w2[1]+a*w[1],a*w2[2]])
        C_=vmul(w,[c*w2[0]+d,c*w2[1],c*w2[2]]); w1=[w[0]+1,w[1],0]; den=vmul(vmul(w1,w1),w1)
        num=[x-y for x,y in zip(vmul(B_,out[-1]),vmul(C_,rm))]; rm=out[-1]; out.append(vmul(num,vinv(den)))
    return out
okA=okB=okC=True
for p in (7,11,13,17,19):
    eps=1 if p%3==1 else -1
    rv=deform(a,b,c,d,8,1); rp=deform(a,b,c,d,7*p,p)
    vs=[r_[0] for r_ in deform(a,b,c,d,p+1,1)]
    alpha=md((vs[p]-vs[1])/p**2,p)
    s=[0,1]; vv=[1,6]
    for nn in range(1,p-1): s.append(((2*nn+1)*(a*nn*nn+a*nn+b)*s[nn]-nn*(c*nn*nn+d)*s[nn-1])*pow((nn+1)**3,-1,p)%p)
    vk=[md(x,p) for x in vs[:p]]
    t=rp[p-1]
    if md(t[0]+3*eps*p,p*p) or md(t[1]+4*eps*p,p*p) or md(t[2],p*p): okB=False
    for m in range(1,7):
        y=[Fr(m-1),Fr(1),Fr(0)]; gam=vmul([y[0]+1,1,0],[4*y[0]+3,4,0]); gam=[x/3 for x in gam]
        corr=[p*p*alpha*x for x in vmul(gam,rv[m-1])]
        if any(md(x-y-z,p**3) for x,y,z in zip(rp[m*p],rv[m],corr)): okA=False; print('A fail',p,m)
        rs=deform_shift(p,Fr(p*m),p)
        for kk in range(p):
            Rk=alpha*vk[kk]-36*eps*s[kk]
            main=vmul(rv[m],rs[kk]); cc=[p*p*Rk*x for x in vmul(gam,rv[m-1])]
            if any(md(x-y-z,p**3) for x,y,z in zip(rp[m*p+kk],main,cc)): okC=False
print('AZ (1) with alpha:',okA,' (2):',okB,' (3):',okC)
