#!/usr/bin/env python3
"""(17,6,72): rho_n(v) as an EXACT deformed binomial transform of a twisted good-side sequence (lem:f72twist).
 (a) operator identities D_x[(1-lam x)^{-1} Z(x/(1-lam x))] = (D_good Z)(x/(1-lam x)) for lam=8 (6A side, w -> -w) and
     lam=9 ((10,3,9) side, w -> -w), symbolic with Z = w^s;
 (b) with G_0=1, (k+v)^2 G_k + (a'(k+v)(k+v-1)+b') G_{k-1} + c'(k+v-1)^2 G_{k-2} = v^2 binom(-v,k) lam^k,
     (a',b',c') = (7,2,-8) for lam=8 and (10,3,9) for lam=9: rho_n = sum_k binom(n+v,k+v)^o lam^{n-k} G_k exactly
     (checked mod v^7, n<=12);
 (c) u_n = sum_k C(n,k) 9^{n-k} (-1)^k a_k, a_k = sum_j C(k,j)^2 C(2j,j), n<=30;
 (d) for lam=8: G_k == (-1)^k rho^{6A}_k(v) - v^3 E_k mod v^4 with E of lem:binomv3 / obs:interp1767, k<=12."""
import sys, os
from fractions import Fraction as Fr
from math import comb, factorial
import sympy as sp
out=[]
def say(*a): s=' '.join(map(str,a)); print(s,flush=True); out.append(s)
x,s,w=sp.symbols('x s w')
th=lambda f,z: sp.expand(z*sp.diff(f,z))
def D(f,a,b,c):
    t1=th(f,x); t2=th(t1,x); return t2-x*(a*(t2+t1)+b*f)+c*x**2*(t2+2*t1+f)
def Dg(Z,a,b,c):
    t1=th(Z,w); t2=th(t1,w); return t2+w*(a*(t2+t1)+b*Z)+c*w**2*(t2+2*t1+Z)
for lam,(a,b,c) in [(8,(7,2,-8)),(9,(10,3,9))]:
    W=x/(1-lam*x)
    lhs=D(W**s/(1-lam*x),17,6,72); rhs=Dg(w**s,a,b,c).subs(w,W)
    say(f'(a) lam={lam}: operator identity:', sp.simplify(sp.expand(sp.simplify(lhs/W**s))-sp.expand(sp.simplify(rhs/W**s)))==0)
K=7; Nmax=12
def mul(P,Q):
    R=[Fr(0)]*K
    for i in range(K):
        if P[i]:
            for j in range(K-i): R[i+j]+=P[i]*Q[j]
    return R
def inv(P):
    R=[Fr(0)]*K; R[0]=1/P[0]
    for k in range(1,K): R[k]=-sum(P[i]*R[k-i] for i in range(1,k+1))/P[0]
    return R
def lin(a,b): P=[Fr(0)]*K; P[0]=Fr(a); P[1]=Fr(b); return P
def cst(a): P=[Fr(0)]*K; P[0]=Fr(a); return P
def add(*Ps): return [sum(t) for t in zip(*Ps)]
def sc(c,P): return [c*t for t in P]
def rhoF():
    r=[cst(1)]; prev=cst(0)
    for n in range(1,Nmax+1):
        N=lin(n,1); N1=lin(n-1,1); N2=mul(N,N); A=add(sc(17,N2),sc(-17,N)); A[0]+=6
        t=add(mul(A,r[-1]),sc(-72,mul(mul(N1,N1),prev))); prev=r[-1]; r.append(mul(t,inv(N2)))
    return r
def twisted(a,b,c,lam,forced=True):
    Y=[cst(1)]; yp=cst(0)
    for k in range(1,Nmax+1):
        N=lin(k,1); N1=lin(k-1,1); A=sc(a,mul(N,N1)); A[0]+=b
        Pk=cst(lam**k)
        for i in range(k): Pk=sc(Fr(1,i+1),mul(Pk,lin(-i,-1)))   # binom(-v,k) lam^k
        rh=[Fr(0),Fr(0)]+Pk[:K-2] if forced else cst(0)
        t=add(rh,sc(-1,mul(A,Y[-1])),sc(-c,mul(mul(N1,N1),yp))); yp=Y[-1]; Y.append(mul(t,inv(mul(N,N))))
    return Y
def Cdeg(n,k):
    P=cst(Fr(1,factorial(n-k)))
    for i in range(k+1,n+1): P=mul(P,lin(i,1))
    return P
rho=rhoF()
for lam,(a,b,c) in [(8,(7,2,-8)),(9,(10,3,9))]:
    Y=twisted(a,b,c,lam)
    ok=all(add(*[sc(lam**(n-k),mul(Cdeg(n,k),Y[k])) for k in range(n+1)])==rho[n] for n in range(Nmax+1))
    say(f'(b) lam={lam}: exact transform mod v^7, n<=12:',ok)
ak=[sum(comb(k,j)**2*comb(2*j,j) for j in range(k+1)) for k in range(31)]
u=[1,6]
for n in range(2,31): u.append(((17*n*n-17*n+6)*u[-1]-72*(n-1)**2*u[-2])//(n*n))
say('(c) u_n = sum C(n,k) 9^(n-k)(-1)^k a_k, n<=30:',all(u[n]==sum(comb(n,k)*9**(n-k)*(-1)**k*ak[k] for k in range(n+1)) for n in range(31)))
G=twisted(7,2,-8,8); g=twisted(7,2,-8,8,forced=False)   # unforced: (-1)^k rho^6A_k(v)
E=[Fr(0)]
for k in range(1,Nmax+1):
    t=Fr((-1)**(k-1)*8**k,k)-(7*k*k-7*k+2)*E[k-1]+(8*(k-1)**2*E[k-2] if k>1 else 0); E.append(t/(k*k))
f=[sum(comb(k,j)**3 for j in range(k+1)) for k in range(Nmax+1)]
ok=all(g[k][0]==(-1)**k*f[k] for k in range(Nmax+1)) and all(G[k][i]==g[k][i] for k in range(Nmax+1) for i in range(3)) and all(G[k][3]==g[k][3]-E[k] for k in range(Nmax+1))
say('(d) G == (-1)^k rho^6A(v) - v^3 E mod v^4, k<=12:',ok)
open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data','anomalous','outside','conjB_f72_twist.txt'),'w').write('\n'.join(out)+'\n')
