"""Residual of the lifted second-solution formula against the good-side truncation:
R = S_p - (A/alpha) T_p - 4c eps p^2 z sum (A+Bk) s_k z^k  (s_k, eps lifted), both embeddings; prints v_p(R)."""
import sys, os, math
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from sympy import primerange, sqrt_mod, jacobi_symbol, factorint
from anomalous_catalogue import SERIES
from math import comb
def apery(N):
    g=[1,5]
    for n in range(1,N): g.append(((2*n+1)*(17*n*n+17*n+5)*g[n]-n**3*g[n-1])//(n+1)**3)
    return g
def zag(a,b,c,K):
    u=[1,b]
    for n in range(1,K): u.append(((a*n*n+a*n+b)*u[n]-c*n*n*u[n-1])//((n+1)**2))
    return u
def sqf(n):
    r=1
    for q,e in factorint(abs(n)).items():
        if e%2: r*=q
    return r if n>0 else -r
def vp(x,p,M):
    x%=M
    if x==0: return 9
    k=0
    while x%p==0: x//=p;k+=1
    return k
def md(x,M): x=Fr(x); return x.numerator*pow(x.denominator,-1,M)%M
G=apery(400)
def run(i,PMAX=200,verbose=True):
    fam,z,A,B,D=SERIES[i]; sg=-1 if fam.startswith('6A') else 1
    a,b,c=(7,2,-8) if sg==-1 else (10,3,9)
    disc=1+4*z if sg==-1 else 1-4*z
    nd=disc.numerator*disc.denominator; m=sqf(nd); s=Fr(math.isqrt(nd//m),disc.denominator)
    bb=(2*z+1) if sg==-1 else (1-2*z)
    U=zag(a,b,c,PMAX+3)
    out=[]
    for p in primerange(17,PMAX):
        if any(q%p==0 for q in (z.numerator,z.denominator,s.numerator,s.denominator,A,m,c)) or jacobi_symbol(m%p,p)!=1: continue
        M=p**4; zz=md(z,M)
        Sp=sum((A+B*k)*comb(2*k,k)*U[k]*pow(zz,k,M) for k in range(p))%M
        sq=[0,1]
        for k in range(2,p):
            mm=k-1; sq.append((2*(2*k-1)*(a*mm*mm+a*mm+b)*sq[k-1]-4*c*mm*(4*mm*mm-1)*sq[k-2])*pow(k**3,-1,M)%M)
        X=zz*sum((A+B*k)*sq[k]*pow(zz,k,M) for k in range(p))%M
        eps=U[p-1]%M
        r=sqrt_mod(m,M); R=[]
        for rr in (r,-r):
            sd=md(s,M)*rr%M
            w0=(md(bb,M)-sd)*pow(2*zz,-1,M)%M
            Q=(1-w0)%M if sg==-1 else (1+w0)%M
            ratio=(w0*(1-w0)*pow(1+w0,-1,M) if sg==-1 else w0*(1+w0)*pow(1-w0,-1,M))%M
            al=(A*Q+B*ratio*sg)%M; be=B*ratio*Q*pow(w0,-1,M)%M
            T=0; wn=1
            for n in range(p): T=(T+(al+be*n)*G[n]*wn)%M; wn=wn*w0%M
            Dl=(Sp-A*pow(al,-1,M)*T)%M
            R.append((Dl-4*c*eps*X*p*p)%M)
        out.append((p,[vp(x,p,M) for x in R], vp(R[0]+R[1],p,M), vp(R[0]-R[1],p,M)))
    return out
if __name__=='__main__':
    for i in map(int,sys.argv[1:]):
        print(i,SERIES[i][:2], run(i))
