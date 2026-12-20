from fractions import Fraction as Fr
import itertools, sys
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
def lin(c0,c1): r=[Fr(0)]*O; r[0]=Fr(c0); r[1]=Fr(c1); return r
def Gam(n,c):
    r=[Fr(1)]+[Fr(0)]*(O-1)
    for i in range(1,n+1): r=mul(r,lin(i,c))
    return r
def add(a,b): return [x+y for x,y in zip(a,b)]
def sc(a,s): return [x*s for x in a]
a,b,c=17,6,72
def rho(N):
    r=[[Fr(1)]+[Fr(0)]*(O-1)]
    for n in range(1,N+1):
        Nn=lin(n,1); Nm=lin(n-1,1)
        t=mul(add(sc(mul(Nn,Nn),a),add(sc(Nn,-a),lin(b,0))),r[n-1])
        if n>=2: t=add(t,sc(mul(mul(Nm,Nm),r[n-2]),-c))
        r.append(mul(t,inv(mul(Nn,Nn))))
    return r
def T(n,l,l2,m):
    s=[Fr(0)]*O
    for k in range(n+1):
        outer=sc(mul(Gam(n,1),inv(mul(Gam(k,l),Gam(n-k,1-l)))),8**(n-k)*(-1)**k)
        inner=[Fr(0)]*O
        for j in range(k+1):
            x=mul(Gam(k,l2),inv(mul(Gam(j,m),Gam(k-j,l2-m))))
            inner=add(inner,mul(mul(x,x),x))
        s=add(s,mul(outer,inner))
    return s
