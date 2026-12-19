"""Reduction of the L8 constant K_p (rem:p3L8(10)) to harmonic sums mod p.

Checks, at all primes 11 <= p < PMAX (default 400), with h=(p-1)/2,
  A1=sum_{r<=h}(-1)^r/r^2, A2=sum(-1)^r/r^3, A3=sum(-1)^r H_r/r^2, A4=sum(-1)^r H_{2r}/r^2:
  (a) A1 == 2 chi_{-4}(p) E_{p-3},  A2 == -B_{p-3}/4                          (mod p)
  (b) S2H := sum_{r<=h} C(2r,r)^2 16^{-r} H_r/r^2 == -8 q_p(2) A1 + 2 A2 - 4 A3 (mod p)
  (c) the remaining congruence 4 A4 - A3 == (17/8) B_{p-3}                     (mod p)
and the exact binomial identity (I) for n <= 40:
  sum_k (-1)^k C(n,k)C(n+k,k) H_k/k^2
     = -4 H_n abar2(n) - 2 abar3(n) + 4 sum_{k<=n} (-1)^(k-1) H_k/k^2,
  abar_s(n) = sum_{k<=n} (-1)^(k-1)/k^s.
"""
import os, sympy as sp
from fractions import Fraction as Fr
from math import comb
PMAX=int(os.environ.get('PMAX',400))
def md(x,p): x=Fr(x); return x.numerator*pow(x.denominator,-1,p)%p
cnt={'a1':0,'a2':0,'b':0,'c':0}; n=0
for p in sp.primerange(11,PMAX):
    n+=1; h=(p-1)//2
    inv=[0]+[pow(k,-1,p) for k in range(1,p)]
    H=[0]
    for i in range(1,p): H.append((H[-1]+inv[i])%p)
    A1=sum((-1)**r*inv[r]**2 for r in range(1,h+1))%p
    A2=sum((-1)**r*inv[r]**3 for r in range(1,h+1))%p
    A3=sum((-1)**r*H[r]*inv[r]**2 for r in range(1,h+1))%p
    A4=sum((-1)**r*H[2*r]*inv[r]**2 for r in range(1,h+1))%p
    S2H=sum(comb(2*r,r)**2*pow(16,-r,p)*H[r]*inv[r]**2 for r in range(1,h+1))%p
    B=md(sp.bernoulli(p-3),p); E=int(sp.euler(p-3))%p; chi=1 if p%4==1 else -1
    q2=((pow(2,p-1,p*p)-1)//p)%p
    cnt['a1']+= A1==2*chi*E%p
    cnt['a2']+= A2==md(Fr(-1,4),p)*B%p
    cnt['b'] += S2H==(-8*q2*A1+2*A2-4*A3)%p
    cnt['c'] += (4*A4-A3)%p==md(Fr(17,8),p)*B%p
print('primes 11 <= p <',PMAX,':',n)
for k,v in cnt.items(): print(' ',k,v,'of',n)
def Hs(m,s=1,alt=False): return sum(Fr((-1)**(k-1) if alt else 1,k**s) for k in range(1,m+1))
ok=all(sum((-1)**k*comb(m,k)*comb(m+k,k)*Hs(k)/Fr(k*k) for k in range(1,m+1))
       ==-4*Hs(m)*Hs(m,2,True)-2*Hs(m,3,True)+4*sum(Fr((-1)**(k-1))*Hs(k)/Fr(k*k) for k in range(1,m+1))
       for m in range(1,41))
print('identity (I) exact for n <= 40:',ok)
