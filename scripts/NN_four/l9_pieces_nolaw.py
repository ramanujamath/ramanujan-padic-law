"""obs:N11039sums, last part: for L9 the pieces of u_{p-1} (second digit of sum a_k, sum a_k H_{3k} mod p, the two
weight-two sums mod p; a_k=(3k)!/(27^k k!^3), k<=p/3) have no law in the basis below (LLL, 11<=p<300).
A law prints as a short relation; "no law" shows as a relation with huge coefficients."""
import sys
sys.path.insert(0,'../d2_four'); sys.path.insert(0,'.')
from common import primes, md, Lm3, fq
from fit_lll import fit
def lam(x,p):
    M=p**4; y=pow(x,p-1,M)-1; s=0; t=1
    for k in range(1,6):
        t=t*y%M; s=(s+(-1)**(k-1)*t*pow(k,-1,M))%M
    return (s//p)%(p*p)
names=['1','chi','q2','q3','q2^2','q3^2','q2q3','L','chiL','chiq2','chiq3','chiq3^2','chiq2^2','chiq2q3']
D={k:[] for k in ['B0d0','B0d1','B0d2','B1d0','B1d1','B1d1b','B2a','B2b']}
for p in primes(11,300):
    M=p**3; L,chi=Lm3(p); m=p//3
    q2=fq(2,p,p);q3=fq(3,p,p); l3=lam(3,p)
    basis=[1,chi,q2,q3,q2*q2%p,q3*q3%p,q2*q3%p,L,chi*L%p,chi*q2%p,chi*q3%p,chi*q3*q3%p,chi*q2*q2%p,chi*q2*q3%p]
    a=1;H=0;H2=0;B0=B1=B2a=B2b=0
    for k in range(m+1):
        if k>0:
            a=a*(3*k-2)*(3*k-1)%M*pow(9*k*k,-1,M)%M
            for i in (3*k-2,3*k-1,3*k): H=(H+pow(i,-1,M))%M; H2=(H2+pow(i*i,-1,M))%M
        B0=(B0+a)%M;B1=(B1+a*H)%M;B2a=(B2a+a*H*H)%M;B2b=(B2b+a*H2)%M
    D['B0d0'].append((p,B0%p,basis))
    x=(B0-chi)%M; 
    if x%p==0: D['B0d1'].append((p,(x//p)%p,basis))
    D['B1d0'].append((p,B1%p,basis))
    y=(B1+chi*l3)%(p*p)
    if y%p==0: D['B1d1'].append((p,(y//p)%p,basis))
    D['B2a'].append((p,B2a,basis)) if False else D['B2a'].append((p,B2a%p,basis))
    D['B2b'].append((p,B2b%p,basis))
    D.setdefault('B0raw',[]).append((p,B0))
for k,v in D.items():
    if k!='B0raw' and v: print(k,len(v),fit(v,names))
