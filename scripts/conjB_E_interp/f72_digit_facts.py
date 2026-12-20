#!/usr/bin/env python3
"""(17,6,72): facts on the binomial-transform route (Observation obs:interp1767).
T_n(v)=sum_k C(n+v,k+v)^o 8^(n-k) (-1)^k rho^6A_k(v), rho = T - v^3 e (Lemma lem:binomv3).
(1) T_{mp}(pv) == T_m(v) and p^3 e_{mp} == e_m mod p^2 (not mod p^3);
(2) exact: (1/p) sum_{0<r<p} C(p,r)(-8)^(-r) f_r = (8^(-p)(u_p+f_p)-1)/p;
(3) sum_{0<r<p} f_r/(r 8^r) == (1/p) log_p(8^(p-1)) mod p^3."""
import sys, os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from math import comb
out=[]
def say(*a): s=' '.join(map(str,a)); print(s,flush=True); out.append(s)
def fr(r): return sum(comb(r,s)**3 for s in range(r+1))
def u(n): return sum((-1)**k*8**(n-k)*comb(n,k)*fr(k) for k in range(n+1))
O=4
def mul(a,b):
    r=[Fr(0)]*O
    for i in range(O):
        if a[i]:
            for j in range(O-i): r[i+j]+=a[i]*b[j]
    return r
def inv(a):
    r=[Fr(0)]*O; r[0]=1/a[0]
    for k in range(1,O): r[k]=-sum(a[j]*r[k-j] for j in range(1,k+1))/a[0]
    return r
def add(a,b): return [x+y for x,y in zip(a,b)]
def sc(a,s): return [x*s for x in a]
def lin(c0,c1): r=[Fr(0)]*O; r[0]=Fr(c0); r[1]=Fr(c1); return r
def rho_gen(Nmax,a,b,c):
    r=[[Fr(1)]+[Fr(0)]*(O-1)]
    for n in range(1,Nmax+1):
        Nn=lin(n,1); Nm=lin(n-1,1)
        t=mul(add(sc(mul(Nn,Nn),a),add(sc(Nn,-a),lin(b,0))),r[n-1])
        if n>=2: t=add(t,sc(mul(mul(Nm,Nm),r[n-2]),-c))
        r.append(mul(t,inv(mul(Nn,Nn))))
    return r
def binomc(n,k):
    r=[Fr(1)]+[Fr(0)]*(O-1)
    for i in range(k+1,n+1): r=mul(r,lin(i,1))
    f=1
    for i in range(1,n-k+1): f*=i
    return sc(r,Fr(1,f))
def val(x,p):
    if x==0: return 99
    v=0; n=x.numerator; d=x.denominator
    while n%p==0: n//=p; v+=1
    while d%p==0: d//=p; v-=1
    return v
for p in (11,13):
    mm=4
    r6=rho_gen(mm*p,7,2,-8)
    def Tn(n):
        s=[Fr(0)]*O
        for k in range(n+1): s=add(s,sc(mul(binomc(n,k),r6[k]),8**(n-k)*(-1)**k))
        return s
    e=[Fr(0)]
    for n in range(1,mm*p+1):
        t=(17*(n*n-n)+6)*e[n-1]+Fr(8**n,n)
        if n>=2: t-=72*(n-1)**2*e[n-2]
        e.append(t/(n*n))
    for m in range(1,mm+1):
        big=Tn(m*p); sm=Tn(m)
        vT=min(val(big[i]*p**i-sm[i],p) for i in range(O))
        vE=val(p**3*e[m*p]-e[m],p)
        say('(1) p=%d m=%d: min val(T_mp(pv)-T_m)=%d, val(p^3e_mp-e_m)=%d'%(p,m,vT,vE))
for p in (11,13,17,19,23,29,31,37,41,43):
    s0=sum(Fr(comb(p,r),p)*Fr((-1)**r,8**r)*fr(r) for r in range(1,p))
    ok2=(s0==(Fr(u(p)+fr(p),8**p)-1)/p)
    c0=sum(Fr(fr(r),r*8**r) for r in range(1,p))
    q=Fr(pow(2,p-1)-1,p); ell=3*q-Fr(3,2)*p*q*q+p*p*q**3
    d=c0-ell; ok3=val(d,p)>=3
    say('p=%d (2) exact identity: %s  (3) sum f_r/(r 8^r) == (1/p)log_p 8^(p-1) mod p^3: %s'%(p,ok2,ok3))
path=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data','anomalous','outside','conjB_f72_routes.txt')
open(path,'w').write('\n'.join(out)+'\n')
