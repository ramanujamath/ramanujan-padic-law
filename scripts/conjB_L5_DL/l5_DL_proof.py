#!/usr/bin/env python3
"""Checks for Lemma lem:L5interp4, Lemma lem:L5mom, Proposition prop:L5lines and
Theorem thm:DLL5 (deformed Lucas congruence (DL_p) for L5 = Zagier (11,3,-1)).

(a) the two certificates (shifted line and s-deformed line) and the two moment
    certificates, symbolically;
(b) the interpolation  rho_n = T^(1,2) - 2/5 D1 + 1/15 D2  mod v^4  and
    D2 = v^3 y_n (explicit harmonic sum = solution of the inhomogeneous recurrence), n <= 40;
(c) the ten-moment functional equals the derivative form;
(d) the digit expansions of both lines at sample lambda, p = 11, 13;
(e) the congruence for rho_{mp}(pv) and for r_{mp}(pv) = beta*rho, 7 <= p <= 43, m <= 6.
"""
import sympy as sp
from fractions import Fraction as Fr
from math import comb
from functools import lru_cache

out=[]
def say(*a):
    s=' '.join(str(x) for x in a); print(s,flush=True); out.append(s)

# ---------- (a) certificates ----------
N,K,s,v=sp.symbols('N K s v')
def fr(d,ss):   # f_s(N-d,K)/f_s(N,K), f_s=G(1+N)G(1+N+K+s)/(G(1+K)^3 G(1+N-K)^2)
    r=sp.Integer(1)
    for t in range(d):
        x=N-t; r*=(x-K)**2/(x*(x+K+ss))
    return r
rK=lambda ss:(N+K+1+ss)*(N-K)**2/(K+1)**3
P=11*N**2-11*N+3
R0=-K**3*(11*N**2-7*N-K**2-6*K*N+5*K)/(N*(N+K)*(N+K-1))
chk0=sp.cancel(N**2-P*fr(1,0)-(N-1)**2*fr(2,0)-(R0.subs(K,K+1)*rK(0)-R0))
say('(a) shifted certificate:',chk0==0)
Pi=(6*s**3*N-3*s**3+43*s**2*N**2-43*s**2*N+12*s**2+88*s*N**3-132*s*N**2+62*s*N-9*s
    +55*N**4-110*N**3+70*N**2-15*N)
a0=N**3*(N-1)*(5*N+3*s-5); a1=(N-1)*Pi; a2=(N-1-s)*(5*N+3*s)*(N+s-1)**3
Ps=(-3*K**2*s**4-14*K**2*s**3*N+9*K**2*s**3-24*K**2*s**2*N**2+33*K**2*s**2*N-9*K**2*s**2
    -18*K**2*s*N**3+39*K**2*s*N**2-24*K**2*s*N+3*K**2*s-5*K**2*N**4+15*K**2*N**3-15*K**2*N**2
    +5*K**2*N+6*K*s**4*N+19*K*s**3*N**2-9*K*s**3+3*K*s**2*N**3+48*K*s**2*N**2-75*K*s**2*N
    +24*K*s**2-38*K*s*N**4+150*K*s*N**3-201*K*s*N**2+104*K*s*N-15*K*s-30*K*N**5+115*K*N**4
    -165*K*N**3+105*K*N**2-25*K*N-3*s**4*N**2-2*s**3*N**3-15*s**3*N**2+12*s**3*N+38*s**2*N**4
    -123*s**2*N**3+117*s**2*N**2-32*s**2*N+88*s*N**5-284*s*N**4+324*s*N**3-148*s*N**2+20*s*N
    +55*N**6-200*N**5+270*N**4-160*N**3+35*N**2)
Rs=-K**3*Ps/(N*(N-1)*(K+s+N)*(K+s+N-1))
chks=sp.cancel(a0-a1*fr(1,s)-a2*fr(2,s)-(Rs.subs(K,K+1)*rK(s)-Rs))
say('(a) s-deformed certificate:',chks==0,' Lambda_0 = 5N(N-1)^2 L:',
    sp.cancel(a0.subs(s,0)/(5*N*(N-1)**2)-N**2)==0, sp.cancel(a1.subs(s,0)/(5*N*(N-1)**2)-P)==0,
    sp.cancel(a2.subs(s,0)/(5*N*(N-1)**2)-(N-1)**2)==0,
    ' P_0(N,0)=5N^2(N-1)^3(11N-7):',sp.expand(Ps.subs({s:0,K:0})-5*N**2*(N-1)**3*(11*N-7))==0)
phi=lambda y:y**3-y
for sig in (1,2):
    ss=(sig-1)*v
    Q=-sp.Rational(1,9)*(phi(N)+phi(N+K+ss)-3*phi(K)-2*phi(N-K))+(sp.Rational(2,3)-N+v+(sig-2)*v)*(N-K)**2
    if sig==1:
        A=-sp.Rational(2,3)*N**3; Bc=sp.Rational(1,3)*N**3; R=2*K**3*(K-N)/(3*(K+N))
    else:
        A=-(30*N**4+51*N**3*v+48*N**2*v**2+20*N*v**3-5*N*v+3*v**4-3*v**2)/(9*(5*N+3*v))
        Bc=(N-v)*(N+v)**3*(5*N+v)/(3*N*(5*N+3*v))
        R=K**3*(10*K*N**3+6*K*N**2*v-10*N**4+12*N**3*v+21*N**2*v**2+8*N*v**3+v**4)/(3*N**2*(5*N+3*v)*(K+N+v))
    c=sp.cancel(Q-A-Bc*fr(1,ss)-(R.subs(K,K+1)*rK(ss)-R))
    say('(a) moment certificate, line',sig,':',c==0)

# ---------- truncated arithmetic in (v, eps), eps^2=0 ----------
O=4; E=2
def Z(): return [[Fr(0)]*E for _ in range(O)]
def one(): r=Z(); r[0][0]=Fr(1); return r
def mul(a,b):
    r=Z()
    for i in range(O):
        for e in range(E):
            if a[i][e]:
                for j in range(O-i):
                    for f in range(E-e): r[i+j][e+f]+=a[i][e]*b[j][f]
    return r
def inv(a):
    a0=a[0][0]; r=Z(); r[0][0]=1/a0
    for i in range(O):
        for e in range(E):
            if i==0 and e==0: continue
            r[i][e]=-sum(a[ii][ee]*r[i-ii][e-ee] for ii in range(i+1) for ee in range(e+1) if (ii,ee)!=(0,0))/a0
    return r
def add(a,b): return [[a[i][e]+b[i][e] for e in range(E)] for i in range(O)]
def sc(a,c): return [[a[i][e]*c for e in range(E)] for i in range(O)]
def lin(c0,cv,cve=0): r=Z(); r[0][0]=Fr(c0); r[1][0]=Fr(cv); r[1][1]=Fr(cve); return r
def Gm(n,cv,cve=0):
    r=one()
    for i in range(1,n+1): r=mul(r,lin(i,cv,cve))
    return r
def Lterm(n,k,lam0,mu0):   # lambda=lam0+eps, mu=mu0+eps
    g=Gm(k,lam0,1); h=Gm(n-k,1-lam0,-1)
    return mul(mul(Gm(n,1),Gm(n+k,mu0,1)),inv(mul(mul(mul(g,g),g),mul(h,h))))
def T(n,lam0,mu0):
    r=Z()
    for k in range(n+1): r=add(r,Lterm(n,k,lam0,mu0))
    return r
def rho(Nmax):
    r=[one()]
    for n in range(1,Nmax+1):
        Nn=lin(n,1); Nm=lin(n-1,1)
        t=mul(add(sc(mul(Nn,Nn),11),add(sc(Nn,-11),lin(3,0))),r[n-1])
        if n>=2: t=add(t,mul(mul(Nm,Nm),r[n-2]))
        r.append(mul(t,inv(mul(Nn,Nn))))
    return r
@lru_cache(None)
def H(m,r=1): return sum(Fr(1,i**r) for i in range(1,m+1))
def ysum(n):
    tot=Fr(0)
    for k in range(n+1):
        b0=H(n+k)-3*H(k)+2*H(n-k); b1=-3*H(n+k,2)+3*H(k,2); b2=9*H(n+k,3)-3*H(k,3)
        e1=H(n)+3*H(n+k)-3*H(k); e2=H(n,2)+9*H(n+k,2)-3*H(k,2)
        tot+=comb(n,k)**2*comb(n+k,k)*(b2+e1*b1+(e1*e1-e2)/2*b0)
    return tot
def yrec(Nmax):
    y=[Fr(0),Fr(21)]
    for n in range(2,Nmax+1):
        y.append(((11*n*n-11*n+3)*y[n-1]+(n-1)**2*y[n-2]+Fr(3*(11*n-7),n*(n-1)))/(n*n))
    return y

# ---------- (b) interpolation ----------
NM=40
R=rho(NM); Y=yrec(NM)
okI=okD=okY=0
for n in range(NM+1):
    t1=T(n,1,2); t2=T(n,1,3)
    val=[t1[i][0]-Fr(2,5)*t1[i][1]+Fr(1,15)*t2[i][1] for i in range(O)]
    okI+= all(val[i]==R[n][i][0] for i in range(O))
    okD+= all(t2[i][1]==0 for i in range(3))
    okY+= (t2[3][1]==Y[n]==ysum(n))
say('(b) interpolation rho = T(1,2)-2/5 D1+1/15 D2 mod v^4, n<=%d:'%NM,okI,'of',NM+1)
say('(b) D2 = O(v^3):',okD,' [v^3]D2 = harmonic sum = recurrence solution:',okY,'of',NM+1)

# ---------- (c) ten moments ----------
l,m=sp.symbols('l m')
def Ef(g):
    d1=sp.diff(g.subs(m,1+l),l).subs(l,1); d2=sp.diff(g.subs(m,2+l),l).subs(l,1)
    return g.subs({l:1,m:2})-sp.Rational(1,3)*d1+sp.Rational(1,15)*(d2-d1)
mom={(0,0):1,(1,0):sp.Rational(2,3),(2,0):sp.Rational(1,3),(3,0):0,(0,1):sp.Rational(5,3),(0,2):sp.Rational(14,5),
     (0,3):5,(1,1):sp.Rational(16,15),(2,1):sp.Rational(7,15),(1,2):sp.Rational(9,5)}
say('(c) derivative form has the ten moments:',all(Ef(l**a*m**b)==w for (a,b),w in mom.items()))

# ---------- (d),(e) digit expansions ----------
def red(x,M): x=Fr(x); return (x.numerator*pow(x.denominator,-1,M))%M
def Bp(p): q=sp.Rational(sp.bernoulli(p-3)); return Fr(int(q.p),int(q.q))
# plain v-series for numeric lambda
def mul1(a,b):
    r=[Fr(0)]*O
    for i in range(O):
        if a[i]:
            for j in range(O-i): r[i+j]+=a[i]*b[j]
    return r
def inv1(a):
    r=[Fr(0)]*O; r[0]=1/a[0]
    for k in range(1,O): r[k]=-sum(a[j]*r[k-j] for j in range(1,k+1))/a[0]
    return r
def add1(a,b): return [x+y for x,y in zip(a,b)]
def sc1(a,c): return [x*c for x in a]
def lin1(c0,c1): r=[Fr(0)]*O; r[0]=Fr(c0); r[1]=Fr(c1); return r
def G1(n,c):
    r=[Fr(1)]+[Fr(0)]*(O-1)
    for i in range(1,n+1): r=mul1(r,lin1(i,c))
    return r
def L1(n,k,lam,mu):
    g=G1(k,lam); h=G1(n-k,1-lam)
    return mul1(mul1(G1(n,1),G1(n+k,mu)),inv1(mul1(mul1(mul1(g,g),g),mul1(h,h))))
def S1(Nint,c):
    r=[Fr(0)]*O
    for b in range(Nint): r=add1(r,mul1(lin1(b,c),lin1(b+1,c)))
    return r
ok=tot=0
for p in (11,13):
    M=p**4; B=Bp(p)
    for sig in (1,2):
        for lam in (Fr(1,3),Fr(2),Fr(-1)):
            mu=sig+lam
            for mm in (1,2,3):
                big=[Fr(0)]*O
                for k in range(mm*p+1): big=add1(big,L1(mm*p,k,lam,mu))
                lhs=[red(big[d]*p**d,M) for d in range(O)]
                s1=[Fr(0)]*O
                for j in range(mm+1):
                    nu=add1(add1(S1(mm,1),S1(mm+j,mu)),add1(sc1(S1(j,lam),-3),sc1(S1(mm-j,1-lam),-2)))
                    s1=add1(s1,mul1(L1(mm,j,lam,mu),add1([Fr(1)]+[Fr(0)]*(O-1),sc1(nu,-Fr(p**3)*B/3))))
                s2=[Fr(0)]*O
                for j in range(mm): s2=add1(s2,mul1(lin1(mm+j,mu),L1(mm-1,j,lam,mu)))
                rhs=add1(s1,sc1(mul1(mul1(lin1(Fr(2,3)-mm,sig-2),lin1(mm,1)),s2),Fr(p**3)*B))
                tot+=1; ok+=([red(rhs[d],M) for d in range(O)]==lhs)
say('(d) digit expansions of both lines (p=11,13, three lambdas, m<=3):',ok,'of',tot)
ok=tot=0; okr=0
for p in [q for q in sp.primerange(7,44)]:
    M=p**4; B=Fr(Bp(p))
    Rr=rho(6*p+1); Rv=[[Rr[n][d][0] for d in range(O)] for n in range(len(Rr))]
    # beta_n(v)=Gamma_2(2n)/Gamma_1(n)^2
    def beta(n,scale):
        num=[Fr(1)]+[Fr(0)]*(O-1)
        for i in range(1,2*n+1): num=mul1(num,lin1(i,2*scale))
        den=[Fr(1)]+[Fr(0)]*(O-1)
        for i in range(1,n+1): den=mul1(den,lin1(i,scale))
        return mul1(num,inv1(mul1(den,den)))
    for mm in range(1,7):
        lhs=[red(Fr(p**d)*Rv[mm*p][d],M) for d in range(O)]
        Nn=lin1(mm,1); N3=mul1(mul1(Nn,Nn),Nn); v3=[Fr(0),Fr(0),Fr(0),Fr(1)]
        rm=Rv[mm]; rm1=Rv[mm-1]
        rhs=add1(mul1(add1([Fr(1),0,0,0],sc1(add1(N3,sc1(v3,-1)),-Fr(2,3)*p**3*B)),rm),
                 sc1(mul1(N3,rm1),Fr(1,3)*p**3*B))
        tot+=1; ok+=([red(x,M) for x in rhs]==lhs)
        # r-form: (1+h v^3) r_mp(pv) = (1+h N^3) r_m + alpha(N-1) r_{m-1}
        h=-Fr(4,3)*p**3*B
        rbig=mul1(beta(mm*p,p),[Fr(p**d)*Rv[mm*p][d] for d in range(O)])
        lhs2=mul1(add1([Fr(1),0,0,0],sc1(v3,h)),rbig)
        rmv=mul1(beta(mm,1),rm); rm1v=mul1(beta(mm-1,1),rm1)
        alpha=sc1(mul1(mul1(Nn,Nn),add1(sc1(Nn,2),[Fr(-1),0,0,0])),Fr(2,3)*p**3*B)
        rhs2=add1(mul1(add1([Fr(1),0,0,0],sc1(N3,h)),rmv),mul1(alpha,rm1v))
        okr+=([red(x,M) for x in lhs2]==[red(x,M) for x in rhs2])
say('(e) rho_{mp}(pv) congruence, 7<=p<=43, m<=6:',ok,'of',tot)
say('(e) (DL_p) with h_p=-4/3 p^3 B, alpha_p(w)=2/3 p^3 B (w+1)^2(2w+1):',okr,'of',tot)
import os
path=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data','anomalous','outside','conjB_L5_DL.txt')
open(path,'w').write('\n'.join(out)+'\n')
