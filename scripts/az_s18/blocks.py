from math import comb
from fractions import Fraction as Fr
def C(a,b): return comb(a,b) if 0<=b<=a else 0
def seq(N):
    a,b,c,d=14,6,192,-12; v=[1]
    for n in range(N):
        nx=((2*n+1)*(a*n*n+a*n+b)*v[-1]-n*(c*n*n+d)*(v[-2] if n>0 else 0)); v.append(nx//(n+1)**3)
    return v
v=seq(20)
def t(n,k): return (-1)**k*C(n,k)*C(2*k,k)*C(2*n-2*k,n-k)*(C(2*n-3*k-1,n)+C(2*n-3*k,n))
def blockcoef(m,j):
    # B_j / (p^2 * 4 S1), S1 = H2_{p/3}
    K=C(m,j)*C(2*j,j)*C(2*m-2*j,m-j)*(m-j)**2
    e=m-3*j
    br=Fr(0)
    if e>=1: br+=C(2*m-3*j-1,m)
    if e>=2: br+=-C(2*m-3*j-2,m)
    q=Fr(2*j+1,2*m-2*j-1)
    if e>=2: br+= -q*(-C(2*m-3*j-2,m))
    if e>=3: br+= -q*(C(2*m-3*j-3,m))
    return Fr(2*(-1)**j*K)*br/4
for m in range(1,8):
    row=[blockcoef(m,j) for j in range(m)]
    print(m,row,'sum',sum(row),'target',Fr(m*(4*m-1),3)*v[m-1], sum(row)==Fr(m*(4*m-1),3)*v[m-1])
# direct check of the per-term formula mod p
ok=True
for p in (13,17,19,23,29,31):
    for m in range(1,7):
        for j in range(m):
            for r in range(1,p):
                k=j*p+r
                if 3*k>m*p: continue
                c=-(-3*r//p)
                K=C(m,j)*C(2*j,j)*C(2*m-2*j,m-j)*(m-j)**2
                if 2*r<p: pred=Fr(2*(-1)**j*K*C(2*m-3*j-c,m),r*r)
                else: pred=-Fr(2*(-1)**j*K*C(2*m-3*j-c,m)*(2*j+1),r*r*(2*m-2*j-1))
                tt=t(m*p,k)
                if tt%p**2: ok=False; print('not div',p,m,j,r)
                x=(tt//p**2-pred.numerator*pow(pred.denominator,-1,p))%p
                if x: ok=False; print('fail',p,m,j,r); break
print('per-term formula mod p, p=13..31, m<=6:',ok)
v=seq(40)
print('identity sum_j blockcoef = m(4m-1)/3 v_{m-1} for m<=30:', all(sum(blockcoef(m,j) for j in range(m))==Fr(m*(4*m-1),3)*v[m-1] for m in range(1,31)))
vv=seq(6*12)
print('small primes p=5,7,11, m<=6 (m<p):',all((vv[m*p]-vv[m]-m*(4*m-1)*pow(3,-1,p**3)*(vv[p]-vv[1])*vv[m-1])%p**3==0 for p in (5,7,11) for m in range(1,min(7,p))))
