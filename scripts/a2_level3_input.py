# Weak Jacobi form of weight 0, index 3 with single polar class (D, r mod 6) given on the command line:
# the input f of thm:level3BEY (d1=21: -21 3; d1=13: -13 1; d1=12: -12 0). Prints integrality check and first coefficients.
# weak Jacobi forms of weight 0, index 3, with q^{-1} allowed: find f with polar part only at D=12n-r^2=-21 (r=±3 mod 6)
from fractions import Fraction as Fr
from collections import defaultdict
QN=14  # q-precision (exponents < QN)
def mul(A,B):
    C=defaultdict(Fr)
    for (n1,r1),a in A.items():
        for (n2,r2),b in B.items():
            if n1+n2<QN: C[(n1+n2,r1+r2)]+=a*b
    return dict(C)
def add(A,B,s=1):
    C=defaultdict(Fr,A)
    for k,v in B.items(): C[k]+=s*v
    return {k:v for k,v in C.items() if v!=0}
def scal(A,s): return {k:v*s for k,v in A.items()}
def qser(coeffs): return {(n,0):Fr(c) for n,c in enumerate(coeffs) if n<QN}
def sigma(n,k): return sum(d**k for d in range(1,n+1) if n%d==0)
E4=qser([1]+[240*sigma(n,3) for n in range(1,QN)])
E6=qser([1]+[-504*sigma(n,5) for n in range(1,QN)])
# Delta
prod={0:1}
import itertools
d=[0]*(QN+1); d[0]=1
for m in range(1,QN+1):
    for _ in range(24):
        for i in range(QN,m-1,-1): d[i]-=d[i-m]
Dl={(n+1,0):Fr(d[n]) for n in range(QN-1)}
# phi_{-2,1} = (zeta-2+zeta^-1) prod (1-q^n zeta)^2(1-q^n zeta^-1)^2/(1-q^n)^4
prd={(0,0):Fr(1)}
for n in range(1,QN):
    for s in (1,-1):
        f={(0,0):Fr(1),(n,s):Fr(-1)}; prd=mul(prd,mul(f,f))
    inv={(n*k,0):Fr(k+1)*Fr(k+2)*Fr(k+3)/6 for k in range(0,QN//n+1)}  # (1-q^n)^-4
    prd=mul(prd,inv)
phm=mul(prd,{(0,1):Fr(1),(0,0):Fr(-2),(0,-1):Fr(1)})
# phi_{0,1} = -12 phi_{-2,1} * wp~ ,  wp~ = 1/12 + zeta/(1-zeta)^2 + sum_n sum_{d|n} d(zeta^d-2+zeta^-d) q^n
# zeta/(1-zeta)^2 * (zeta-2+zeta^-1) = -1 ; handle by direct formula
wpq={}
for n in range(1,QN):
    for dd in range(1,n+1):
        if n%dd==0:
            for r,c in ((dd,1),(0,-2),(-dd,1)): wpq[(n,r)]=wpq.get((n,r),Fr(0))+dd*c
ph0=add(phm, scal(mul(phm,wpq),12))
ph0=add(ph0,scal(prd,12))
print('phi01 q^0:',sorted((k,v) for k,v in ph0.items() if k[0]==0))
print('phi01 q^1:',sorted((k,v) for k,v in ph0.items() if k[0]==1))
# basis of Delta^-1 * J^weak_{12,3}: phm^a ph0^(3-a) * M_{12+2a}
def mf(k):
    out=[]
    for a in range(0,k//4+1):
        for b in range(0,k//6+1):
            if 4*a+6*b==k:
                t={(0,0):Fr(1)}
                for _ in range(a): t=mul(t,E4)
                for _ in range(b): t=mul(t,E6)
                out.append(t)
    return out
QN0=QN
basis=[]
for a in range(4):
    j=1
    pw={(0,0):Fr(1)}
    for _ in range(a): pw=mul(pw,phm)
    for _ in range(3-a): pw=mul(pw,ph0)
    for g in mf(12+2*a): basis.append(mul(pw,g))
# divide by Delta: multiply by Delta^-1 series: q^-1 * prod(1-q^n)^-24
dinv=[0]*(QN+2); dinv[0]=1
for m in range(1,QN+2):
    for _ in range(24):
        for i in range(m,QN+2): dinv[i]+=dinv[i-m]
DI={(n-1,0):Fr(dinv[n]) for n in range(QN+1)}
B2=[ {k:v for k,v in mul(b,DI).items() if k[0]<QN-2} for b in basis]
print(len(B2),'basis forms')
# polar coefficients: classes (D, r mod 6 up to sign) with D<0
def cls(n,r): return (12*n-r*r, min(r%6,(-r)%6))
polar=sorted({cls(n,r) for b in B2 for (n,r) in b if 12*n-r*r<0})
print('polar classes',polar)
import sympy as sp
M=sp.Matrix([[ sum(v for (n,r),v in b.items() if cls(n,r)==pc and (n,r)==min([(n2,r2) for (n2,r2) in b if cls(n2,r2)==pc] or [(n,r)])) for b in B2] for pc in polar])
# simpler: take representative coefficient for each class: choose canonical (n,r) with minimal n having that class
def rep(pc):
    D,r0=pc
    for n in range(-1,QN):
        for r in range(-10,11):
            if cls(n,r)==pc: return (n,r)
reps={pc:rep(pc) for pc in polar}
M=sp.Matrix([[ sp.Rational(b.get(reps[pc],0)) for b in B2] for pc in polar])
import sys
TG=(int(sys.argv[1]),int(sys.argv[2]))
target=sp.Matrix([1 if pc==TG else 0 for pc in polar])
sol=M.gauss_jordan_solve(target)
x=sol[0].subs({s:0 for s in sol[0].free_symbols})
f={}
for xi,b in zip(x,B2):
    for k,v in b.items(): f[k]=f.get(k,0)+sp.Rational(xi)*sp.Rational(v)
f={k:v for k,v in f.items() if v!=0}
print('free params',sol[1]); print('x =',list(x))
nonint=[(k,v) for k,v in f.items() if not v.is_integer]
print('nonintegral coefficients:',len(nonint),'max n',max(k[0] for k in f))
for n in range(-1,2):
    print(n, sorted(((r,v) for (nn,r),v in f.items() if nn==n and r>=0)))
print('phm q1', sorted((k,v) for k,v in phm.items() if k[0]==1))
