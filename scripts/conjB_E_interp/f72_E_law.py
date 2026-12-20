#!/usr/bin/env python3
"""(17,6,72): Lucas law of the 6A-side v^3 term E (e_n = sum_k C(n,k) 8^(n-k) E_k).
E_0=0, k^2E_k+(7k^2-7k+2)E_{k-1}-8(k-1)^2E_{k-2} = (-1)^(k-1) 8^k/k; g_k=(-1)^k f_k.
Claim (numerical): p^3 E_{jp} == E_j + p^3 B_{p-3}( -(1/3)j^3 E_j - (7/6) j^3 E_{j-1} + (14/9)(g_j-(-8)^j) ) mod p^4, 1<=j<p.
Also E_j = 8(sigma_j A_j - g_j Bs_j), A_j=sum_{i<=j} g_{i-1}/i, Bs_j=sum_{i<=j} sigma_{i-1}/i (exact, sigma the second solution)."""
import sys,os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from f72_padic import Pd,setp
from fractions import Fraction as Fr
from math import comb
import sympy as sp
out=[]
def say(*a): s=' '.join(map(str,a)); print(s,flush=True); out.append(s)
# exact identity
J=15
g=[(-1)**k*sum(comb(k,s)**3 for s in range(k+1)) for k in range(J+1)]
sig=[Fr(0),Fr(1)]
for k in range(2,J+1): sig.append((-(7*k*k-7*k+2)*sig[k-1]+8*(k-1)**2*sig[k-2])/(k*k))
E=[Fr(0)]
for k in range(1,J+1):
    t=Fr((-1)**(k-1)*8**k,k)-(7*k*k-7*k+2)*E[k-1]
    if k>=2: t+=8*(k-1)**2*E[k-2]
    E.append(t/(k*k))
A=[Fr(0)];Bs=[Fr(0)]
for i in range(1,J+1): A.append(A[-1]+Fr(g[i-1],i)); Bs.append(Bs[-1]+sig[i-1]/i)
say('E_j = 8(sigma_j A_j - g_j Bs_j), j<=15:',all(E[j]==8*(sig[j]*A[j]-g[j]*Bs[j]) for j in range(J+1)))
tot=ok=0
for p in sp.primerange(11,60):
    setp(p,16); F=Pd.frac
    Ep=[F(0)]
    for k in range(1,p*(p-1)+1):
        t=F((-1)**(k-1)*8**k,k)-F(7*k*k-7*k+2)*Ep[k-1]
        if k>=2: t=t+F(8*(k-1)**2)*Ep[k-2]
        Ep.append(t*F(1,k*k))
    Bq=sp.Rational(sp.bernoulli(p-3)); Bv=F(int(Bq.p),int(Bq.q))
    gp=[(-1)**k*sum(comb(k,s)**3 for s in range(k+1)) for k in range(p)]
    for j in range(1,p):
        rhs=Ep[j]+F(p**3)*Bv*(F(-j**3,3)*Ep[j]+F(-7*j**3,6)*Ep[j-1]+F(14,9)*F(gp[j]-(-8)**j))
        d=Ep[j*p]*F(p**3)-rhs
        tot+=1; ok+= (d.u==0 or d.v>=4)
say('E law mod p^4, 11<=p<60, 1<=j<p:',ok,'of',tot)
open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data','anomalous','outside','conjB_f72_E_law.txt'),'w').write('\n'.join(out)+'\n')
