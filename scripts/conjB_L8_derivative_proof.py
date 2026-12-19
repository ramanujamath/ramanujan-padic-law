"""prop:L8deriv, lem:L8vprime, rem:L8derivproof in sec/digits.tex (2026-12-19). L8, C-family (12,4,32).
Checks: (1) lem:L8vprime exactly, n<60; (2) prop:L8deriv exactly, n<60; (3) sigma_n = 0 exactly, n<60;
(4) the evaluation Phi'(n) = ell_n Phi(n) + (rational part) + (digamma part) against numerical differentiation, n<=4, 30 digits;
(5) partial fractions R_n rho_n = sum(-2 alpha u^-3 - beta u^-2), n<5 (sympy).
Usage: python3 conjB_L8_derivative_proof.py"""
import sys, os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from math import factorial as f
import mpmath as mp, sympy as sp
from conjB_L8_derivative_closedform import varsigma
a_,b_,c_=12,4,32
def rfirst(N):
    mul=lambda A,B:[A[0]*B[0],A[0]*B[1]+A[1]*B[0]]; inv=lambda A:[1/A[0],-A[1]/A[0]**2]
    ym2=[Fr(0),Fr(0)]; ym1=[Fr(1),Fr(0)]; r=[ym1]
    for k in range(1,N):
        X=[Fr(k),Fr(1)]
        Pk=mul([Fr(2*(2*k-1)),Fr(4)],[Fr(a_*k*k-a_*k+b_),Fr(2*a_*k-a_)])
        Qk=mul(mul([Fr(4*c_*(k-1)),Fr(4*c_)],[Fr(2*k-3),Fr(2)]),[Fr(2*k-1),Fr(2)])
        y=mul([x-z for x,z in zip(mul(Pk,ym1),mul(Qk,ym2))],inv(mul(mul(X,X),X))); r.append(y); ym2,ym1=ym1,y
    return r
N=60; M=2*N+4
def ps(fn,z=Fr(0)):
    out=[z]
    for m in range(M): out.append(out[-1]+fn(m))
    return out
H=ps(lambda m:Fr(1,m+1)); O=ps(lambda m:Fr(1,2*m+1)); H2=ps(lambda m:Fr(1,(m+1)**2)); O2=ps(lambda m:Fr(1,(2*m+1)**2))
Hb=ps(lambda m:Fr((-1)**(m+1),m+1)); Hb2=ps(lambda m:Fr((-1)**(m+1),(m+1)**2))
E=ps(lambda m:Fr((-1)**m,(2*m+1)**2)); F=ps(lambda m:Fr((-1)**m,2*m+1)); E3=ps(lambda m:Fr((-1)**m,(2*m+1)**3))
P_=ps(lambda j:F[j+1]*(Fr(1,2*j+1)-Fr(1,j+1)))
Q_=ps(lambda j:2*F[j+1]/(2*j+1)**2+2*E[j+1]/(2*j+1)-F[j+1]/(j+1)**2-2*E[j+1]/(j+1))
t=lambda n,k: Fr(f(2*n)*f(2*k)*f(2*n-2*k), f(n)*f(k)**3*f(n-k)**3)
vs=varsigma(N); s=[x[1]/128 for x in vs]; sd=[x[2]/128 for x in vs]; r=rfirst(N)
vd=lambda n: sum(t(n,k)*(2*O[n]+2*O[n-k]-2*H[n-k]) for k in range(n+1))
print('(1) lem:L8vprime, n<60:', all(r[n][1]==vd(n) for n in range(N)))
def rhs(n):
    d=[H[k]-H[n-k]+O[n-k]-O[k] for k in range(n+1)]
    return 2*O[n]*s[n]-sum(t(n,k)*(E3[k]+d[k]*E[k]/2-Q_[k]/4-d[k]*P_[k]/2) for k in range(n+1))
print('(2) prop:L8deriv, n<60:', all(sd[n]+2*s[n]==rhs(n) for n in range(N)))
def sigma(n):
    d=[H[k]-H[n-k]+O[n-k]-O[k] for k in range(n+1)]
    return -sum(t(n,k)*(H2[k]-Hb2[k]-2*O2[k]+2*d[k]*(H[k]-Hb[k]-O[k])) for k in range(n+1))
print('(3) sigma_n = 0, n<60:', all(sigma(n)==0 for n in range(N)))
mp.mp.dps=30
G=mp.catalan; L2=mp.log(2); g=mp.euler; c0=g+4*L2; b3=mp.pi**3/32
kap=lambda x: mp.digamma(x+1)-2*mp.digamma(x+mp.mpf(1)/2)
K2=mp.nsum(lambda u:(-1)**int(u)*kap(u)/(u+0.5)**2,[0,mp.inf],method='alternating')
def Phi(x):
    cc=mp.power(4,x)*mp.gamma(2*x+1)/mp.gamma(x+1)
    R=lambda u: mp.gamma(u+x+1)*mp.gamma(u+0.5)**2/(mp.gamma(u+1)*mp.gamma(u+x+1.5)**2)
    return cc*mp.nsum(lambda u:(-1)**int(u)*R(u),[0,mp.inf],method='alternating')
fl=lambda q: mp.mpf(q.numerator)/q.denominator
res=[]
for n in range(5):
    v=sum(fl(t(n,k)) for k in range(n+1))
    pred=4*G*fl(vd(n))+(4*G*(mp.log(4)-g)-16*b3+K2)*v-80*L2*fl(s[n])-16*fl(rhs(n))
    res.append(mp.nstr(pred-mp.diff(Phi,n),5))
print("(4) Phi'(n) evaluation, n<=4:",res)
u=sp.symbols('t'); h=sp.Rational(1,2); ok=True
for n in range(5):
    R=sp.prod([u+i for i in range(1,n+1)])/sp.prod([(u+i+h)**2 for i in range(n+1)])
    rho=sum(1/(u+i) for i in range(1,n+1))-2*sum(1/(u+i+h) for i in range(n+1)); pf=0
    for j in range(n+1):
        gg=sp.cancel(R*(u+j+h)**2); pf+=-2*gg.subs(u,-j-h)/(u+j+h)**3-sp.diff(gg,u).subs(u,-j-h)/(u+j+h)**2
    ok&=sp.simplify(R*rho-pf)==0
print('(5) partial fractions, n<5:',ok)
