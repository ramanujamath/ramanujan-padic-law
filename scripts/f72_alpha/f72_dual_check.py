#!/usr/bin/env python3
"""Checks lem:f72dual and the dilogarithm forms of W3 and C (cor:f72dilog) at primes p = 1 mod 12.
Z(a,b) = sum_{1<=m<=M<p} a^m b^M/(mM) == Li2(b) - Li2(1-b) + sum_k (-1)^k (1-a)^k b^k (1-b)^(p-k)/k^2 + b^p Li2(1-a) (mod p).
"""
import random, os
out=[]
def log(s): print(s); out.append(s)
def run(p):
    inv=lambda x: pow(x%p,p-2,p)
    def Z(a,b):
        s=0;T=0
        for M in range(1,p):
            T=(T+pow(a,M,p)*inv(M))%p; s=(s+pow(b,M,p)*inv(M)*T)%p
        return s
    def L2(z): return sum(pow(z%p,k,p)*inv(k*k) for k in range(1,p))%p
    def dual(a,b): return (L2(b)-L2(1-b)+sum((-1)**k*pow(1-a,k,p)*pow(b,k,p)*pow(1-b,p-k,p)*inv(k*k) for k in range(1,p))+pow(b,p,p)*L2(1-a))%p
    ok=all(Z(a,b)==dual(a,b) for a,b in [(random.randrange(p),random.randrange(p)) for _ in range(8)])
    sq=lambda a: next(x for x in range(p) if x*x%p==a%p)
    I=sq(-1); s3=sq(3); h=(p-1)//2
    W3=0;T3=0
    for N in range(1,h+1):
        T3=(T3+pow(3,N,p)*inv(N))%p; W3=(W3+(-1)**N*inv(N)*T3)%p
    from math import comb
    C=sum(comb(2*k,k)*inv(k*k) for k in range(1,p))%p
    W3d=sum(dual(e*s3,f*I) for e in (1,-1) for f in (1,-1))%p
    Cd=(sum(dual(e*I*s3,f) for e in (1,-1) for f in (1,-1))-sum(dual(e,f) for e in (1,-1) for f in (1,-1)))%p
    return ok, W3==W3d, C==Cd
for p in [13,37,61,73,97,109,157,181]:
    log(f"p={p}: duality at 8 random (a,b), W3 = sum Z(+-sqrt3,+-i), C = sum Z(+-i sqrt3,+-1) - sum Z(+-1,+-1): {run(p)}")
d=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data','anomalous','outside')
open(os.path.join(d,'f72_dual_check.txt'),'w').write('\n'.join(out)+'\n')
