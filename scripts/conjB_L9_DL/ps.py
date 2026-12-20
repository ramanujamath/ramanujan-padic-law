from fractions import Fraction as Fr
K=4
def z(): return [Fr(0)]*K
def one(): r=z(); r[0]=Fr(1); return r
def mul(P,Q):
    R=z()
    for i in range(K):
        if P[i]:
            for j in range(K-i): R[i+j]+=P[i]*Q[j]
    return R
def inv(P):
    R=z(); R[0]=1/P[0]
    for k in range(1,K): R[k]=-sum(P[i]*R[k-i] for i in range(1,k+1))/P[0]
    return R
def lin(c0,c1): P=z(); P[0]=Fr(c0); P[1]=Fr(c1); return P
def add(P,Q): return [x+y for x,y in zip(P,Q)]
def sub(P,Q): return [x-y for x,y in zip(P,Q)]
def sc(c,P): return [c*x for x in P]
def vp(x,p):
    if x==0: return 99
    n,d=x.numerator,x.denominator; e=0
    while n%p==0: n//=p; e+=1
    while d%p==0: d//=p; e-=1
    return e
def vpP(P,p): return min(vp(x,p) for x in P)
def rhoseq(a,b,c,Nmax,s):
    r=[one()]; prev=z()
    for n in range(1,Nmax+1):
        Nn=lin(n,s); N2=mul(Nn,Nn); Nm=lin(n-1,s); Nm2=mul(Nm,Nm)
        A=[a*(u-y) for u,y in zip(N2,Nn)]; A[0]+=b
        t=[u-c*y for u,y in zip(mul(A,r[-1]),mul(Nm2,prev))]
        prev=r[-1]; r.append(mul(t,inv(N2)))
    return r
