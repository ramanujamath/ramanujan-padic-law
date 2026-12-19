"""rem:L8derivproof in sec/digits.tex (2026-12-19). L8, C-family (12,4,32).
(a) v'_n = r'_n(0) = sum_k t(n,k)(2H_{2n}-H_n-3H_{n-k}+2H_{2n-2k}), exact for n<29;
(b) 16 s'_n - 4G v'_n + Phi'(n) - Phi'(0) v_n = C s_n with one constant C (mpmath, 30 digits, n<8);
(c) R_n(t) rho_n(t) = sum_k (-2 alpha_k u_k^-3 - beta_k u_k^-2), u_k = t+k+1/2 (sympy, n<5).
Usage: python3 conjB_L8_derivative_proof_route.py"""
import sys, os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from math import factorial as f
import mpmath as mp, sympy as sp
from conjB_L8_derivative_closedform import varsigma
a,b,c=12,4,32
def rfirst(N):
    mul=lambda A,B:[A[0]*B[0],A[0]*B[1]+A[1]*B[0]]; inv=lambda A:[1/A[0],-A[1]/A[0]**2]
    ym2=[Fr(0),Fr(0)]; ym1=[Fr(1),Fr(0)]; r=[ym1]
    for k in range(1,N):
        X=[Fr(k),Fr(1)]
        Pk=mul([Fr(2*(2*k-1)),Fr(4)],[Fr(a*k*k-a*k+b),Fr(2*a*k-a)])
        Qk=mul(mul([Fr(4*c*(k-1)),Fr(4*c)],[Fr(2*k-3),Fr(2)]),[Fr(2*k-1),Fr(2)])
        y=mul([x-z for x,z in zip(mul(Pk,ym1),mul(Qk,ym2))],inv(mul(mul(X,X),X))); r.append(y); ym2,ym1=ym1,y
    return r
H=[Fr(0)]
for m in range(1,80): H.append(H[-1]+Fr(1,m))
t_=lambda n,k: Fr(f(2*n)*f(2*k)*f(2*n-2*k), f(n)*f(k)**3*f(n-k)**3)
vd=lambda n: sum(t_(n,k)*(2*H[2*n]-H[n]-3*H[n-k]+2*H[2*n-2*k]) for k in range(n+1))
r=rfirst(29)
print("(a) v'_n formula, n<29:", all(r[n][1]==vd(n) for n in range(29)))
mp.mp.dps=30
def Phi(x):
    cc=mp.power(4,x)*mp.gamma(2*x+1)/mp.gamma(x+1)
    R=lambda t: mp.gamma(t+x+1)*mp.gamma(t+0.5)**2/(mp.gamma(t+1)*mp.gamma(t+x+1.5)**2)
    return cc*mp.nsum(lambda t:(-1)**int(t)*R(t),[0,mp.inf],method='alternating')
vs=varsigma(9); s=[x[1]/128 for x in vs]; sd=[x[2]/128 for x in vs]; fl=lambda q: mp.mpf(q.numerator)/q.denominator
dP0=mp.diff(Phi,0)
print('(b) C_n, n=1..7:',[mp.nstr((16*fl(sd[n])-4*mp.catalan*fl(vd(n))+mp.diff(Phi,n)-dP0*fl(r[n][0]))/fl(s[n]),16) for n in range(1,8)])
t=sp.symbols('t'); h=sp.Rational(1,2); ok=True
for n in range(5):
    R=sp.prod([t+i for i in range(1,n+1)])/sp.prod([(t+i+h)**2 for i in range(n+1)])
    rho=sum(1/(t+i) for i in range(1,n+1))-2*sum(1/(t+i+h) for i in range(n+1)); pf=0
    for j in range(n+1):
        g=sp.cancel(R*(t+j+h)**2); pf+=-2*g.subs(t,-j-h)/(t+j+h)**3-sp.diff(g,t).subs(t,-j-h)/(t+j+h)**2
    ok&=sp.simplify(R*rho-pf)==0
print('(c) partial fractions of R_n rho_n, n<5:',ok)
