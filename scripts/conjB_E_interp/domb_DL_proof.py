#!/usr/bin/env python3
"""Domb's family: lem:dombinterp and thm:DLdomb.
 (a) the two Zeilberger certificates (R, R'=k^3/n) for F(n,k)=C(n,k)^2 C(2k,k) C(2n-2k,n-k), symbolically;
 (b) (1+v)^3 D^(mu)_1 == 4(mu^3+(1-mu)^3) v^3 mod v^4, symbolically in mu;
 (c) lem:dombinterp (1) and (2) exactly over Q for n<=14;
 (d) the r-factor -(2r-p)!/(r^2 r!^2) C(2p-2r,p-r) == -2/(p-r)^3 mod p for 2r>p, and the mirror case, p<60;
 (e) thm:DLdomb: delta_mp(pv) == (1-(2/9)p^3B(N^3-v^3)) delta_m + (56/9)p^3B N^3 delta_{m-1} mod (p^4,v^4),
     p<=13 all m<p, 17<=p<=23 m<=6."""
import sys
from fractions import Fraction as Fr
from math import comb, factorial
import sympy as sp
out=[]
def say(*a):
    s=' '.join(map(str,a)); print(s,flush=True); out.append(s)
n,k,mu,v=sp.symbols('n k mu v')
Fs=lambda a,b: sp.binomial(a,b)**2*sp.binomial(2*b,b)*sp.binomial(2*a-2*b,a-b)
f0=Fs(n,k)
q=lambda e: sp.combsimp(sp.gammasimp(e/f0))
r1,rm,rk=q(Fs(n+1,k)),q(Fs(n-1,k)),q(Fs(n,k+1))
R=lambda a,b: -2*b**3*(4*b**3-18*b**2*a-12*b**2+26*b*a**2+37*b*a+11*b-12*a**3-26*a**2-16*a-2)/(b-a-1)**3
Rp=lambda a,b: b**3/a
say('(a) certificate 1:',sp.simplify((n+1)**3*r1-(2*n+1)*(10*n**2+10*n+4)+64*n**3*rm-(R(n,k+1)*rk-R(n,k)))==0)
say('(a) certificate 2:',sp.simplify(3*k*(n-k)-n**2*(1-4*rm)-(Rp(n,k+1)*rk-Rp(n,k)))==0)
nu=1-mu
F10=lambda m_: 2*(1+v)**2*(1+2*m_*v)/(1+m_*v)**3
D1=sp.series((1+v)**3*(F10(nu)+F10(mu))-(1+2*v)*(4+10*v+10*v**2),v,0,4).removeO()
say('(b) (1+v)^3 D1 - 4(mu^3+(1-mu)^3)v^3 mod v^4:',sp.expand(D1-4*(mu**3+nu**3)*v**3)==0)
# (c) exact power series mod v^4
Dg=4
def ps(c): return [Fr(c)]+[Fr(0)]*(Dg-1)
def lin(a,b): return [Fr(a),Fr(b)]+[Fr(0)]*(Dg-2)
def add(x,y): return [a+b for a,b in zip(x,y)]
def sub(x,y): return [a-b for a,b in zip(x,y)]
def sc(c,x): return [Fr(c)*a for a in x]
def mul(x,y):
    r=[Fr(0)]*Dg
    for i in range(Dg):
        for j in range(Dg-i): r[i+j]+=x[i]*y[j]
    return r
def inv(x):
    r=[Fr(0)]*Dg; r[0]=1/x[0]
    for t in range(1,Dg): r[t]=-sum(x[i]*r[t-i] for i in range(1,t+1))/x[0]
    return r
def dv(x,y): return mul(x,inv(y))
def pw(x,e):
    r=ps(1)
    for _ in range(e): r=mul(r,x)
    return r
def G(c,m):
    r=ps(1)
    for i in range(1,m+1): r=mul(r,lin(i,c))
    return r
def delta(M):
    g=[ps(1)]
    for t in range(1,M+1):
        N=lin(t,1); Mm=lin(t-1,1)
        rhs=mul(mul(sub(sc(2,N),ps(1)),add(sc(10,mul(N,Mm)),ps(4))),g[t-1])
        if t>=2: rhs=sub(rhs,sc(64,mul(pw(Mm,3),g[t-2])))
        g.append(dv(rhs,pw(N,3)))
    return g
def Fmu(m_,m,j):
    Bn=dv(G(1,m),mul(G(m_,j),G(1-m_,m-j)))
    t=mul(mul(Bn,Bn),dv(G(2*m_,2*j),mul(G(m_,j),G(m_,j))))
    return mul(t,dv(G(2-2*m_,2*m-2*j),mul(G(1-m_,m-j),G(1-m_,m-j))))
W={Fr(0):Fr(-1,3),Fr(1,2):Fr(4,3)}
dl=delta(14)
ok1=ok2=True
for t in range(15):
    s=ps(0)
    for m_,w in W.items():
        for j in range(t+1): s=add(s,sc(w,Fmu(m_,t,j)))
    ok1&= not any(sub(s,dl[t]))
    if t>=1:
        N=lin(t,1); s=ps(0)
        for m_,w in W.items():
            for j in range(t+1):
                J=lin(j,m_); s=add(s,sc(w,mul(Fmu(m_,t,j),mul(J,sub(N,J)))))
        ok2&= not any(sub(s,sc(Fr(1,3),mul(mul(N,N),sub(dl[t],sc(4,dl[t-1]))))))
say('(c) lem:dombinterp(1), n<=14:',ok1,'  (2), 1<=n<=14:',ok2)
def isprime(x): return x>1 and all(x%d for d in range(2,int(x**.5)+1))
ok=True
for p in [x for x in range(5,60) if isprime(x)]:
    for r in range(1,p):
        if 2*r>p: val=-factorial(2*r-p)*comb(2*p-2*r,p-r)*pow(r*r*factorial(r)**2,-1,p); s_=p-r
        else: val=-factorial(p-2*r)*comb(2*r,r)*pow(r*r*factorial(p-r)**2,-1,p); s_=r
        ok&=(val-(-2*pow(s_**3,-1,p)))%p==0
say('(d) r-factor == -2/s^3 mod p, 5<=p<60:',ok)
def bern(m):
    Bs=[Fr(1)]
    for t in range(1,m+1): Bs.append(-sum(comb(t+1,i)*Bs[i] for i in range(t))/(t+1))
    return Bs[m]
tot=good=0
for p in [5,7,11,13,17,19,23]:
    qq=p**4; B=bern(p-3); M=p-1 if p<=13 else 6
    g=delta(M*p)
    for m in range(1,M+1):
        N=lin(m,1); N3=pw(N,3)
        rhs=add(mul(add(ps(1),sc(Fr(-2,9)*p**3*B,sub(N3,[0,0,0,1]))),g[m]),sc(Fr(56,9)*p**3*B,mul(N3,g[m-1])))
        lhs=[g[m*p][d]*p**d for d in range(Dg)]
        tot+=1; good+=all(x.numerator*pow(x.denominator,-1,qq)%qq==0 for x in sub(lhs,rhs))
say(f'(e) thm:DLdomb: {good} of {tot}')
with open(sys.argv[1] if len(sys.argv)>1 else 'data/anomalous/outside/conjB_domb_DL_proof.txt','w') as fh: fh.write('\n'.join(out)+'\n')
