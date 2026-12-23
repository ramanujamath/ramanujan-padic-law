from fractions import Fraction as Fr
from math import factorial
K=4
def mul(P,Q):
    R=[Fr(0)]*K
    for i in range(K):
        if P[i]:
            for j in range(K-i): R[i+j]+=P[i]*Q[j]
    return R
def add(P,Q): return [a+b for a,b in zip(P,Q)]
def sc(c,P): return [c*a for a in P]
def inv(P):
    R=[Fr(0)]*K; R[0]=1/P[0]
    for k in range(1,K): R[k]=-sum(P[i]*R[k-i] for i in range(1,k+1))/P[0]
    return R
def lin(c0,c1): return [Fr(c0),Fr(c1),Fr(0),Fr(0)]
ONE=lin(1,0)
def rseq(a,b,c,N,s):
    r=[ONE]; prev2=[Fr(0)]*K; prev=ONE
    for n in range(1,N):
        x=lin(n,s); x1=lin(n-1,s)
        q=sc(a,mul(x1,x1)); q=add(q,sc(a,x1)); q[0]+=b
        al=mul(sc(2,lin(2*n-1,2*s)),q)
        be=sc(4*c,mul(mul(x1,lin(2*n-3,2*s)),lin(2*n-1,2*s)))
        val=mul(add(mul(al,prev),sc(-1,mul(be,prev2))),inv(mul(mul(x,x),x)))
        r.append(val); prev2,prev=prev,val
    return r
def beta(n,s):
    P=ONE
    for i in range(1,n+1): P=mul(P,mul(sc(2,lin(2*i-1,2*s)),inv(lin(i,s))))
    return P
def binomv(N,k0,s,shift=0):
    """C°(N+s v, k0+s v) = prod_{i=k0+1}^{N}(i+s v)/(N-k0)!"""
    P=ONE
    for i in range(k0+1,N+1): P=mul(P,lin(i,s))
    return sc(Fr(1,factorial(N-k0)),P)
def binom_series(s,k,c=1):
    """binom(-s v, k) as series: prod_{i=0}^{k-1}(-s v - i)/k!"""
    P=ONE
    for i in range(k): P=mul(P,lin(-i,-s))
    return sc(Fr(1,factorial(k)),P)
def Gseq(N,s,lam=8,ap=7,bp=2,cp=-8):
    """twisted good side of lem:f72twist with v -> s v"""
    G=[ONE]; Gm1=[Fr(0)]*K
    for k in range(1,N):
        x=lin(k,s); x1=lin(k-1,s)
        rhs=mul(mul(lin(0,s),lin(0,s)),sc(Fr(lam)**k,binom_series(s,k)))
        t=sc(ap,mul(x,x1)); t[0]+=bp
        val=add(rhs,sc(-1,mul(t,G[k-1])))
        val=add(val,sc(-cp,mul(mul(x1,x1),G[k-2] if k>=2 else [Fr(0)]*K)))
        G.append(mul(val,inv(mul(x,x))))
    return G
