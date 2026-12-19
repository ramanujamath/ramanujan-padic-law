"""AZ = Cooper s18 = (14,6,192,-12): lem:AZp3 and the v=0 block structure.
Checks s18(p) = 6 + 4 p^2 H2_{floor(p/3)} mod p^3, v_mp - v_m = m(4m-1)/3 (v_p-v_1) v_{m-1} mod p^3 (m<=5),
and reconstructs the block coefficients of the p-not-dividing-k terms as rational multiples of 4 H2.
Usage: python3 scripts/az_s18_p3.py"""
from math import comb
from fractions import Fraction as Fr
from sympy import primerange
from sympy.ntheory.modular import crt
def C(a,b): return comb(a,b) if 0<=b<=a else 0
def t(n,k): return (-1)**k*C(n,k)*C(2*k,k)*C(2*n-2*k,n-k)*(C(2*n-3*k-1,n)+C(2*n-3*k,n))
def seq(N):
    a,b,c,d=14,6,192,-12; v=[1]
    for n in range(N):
        nx=((2*n+1)*(a*n*n+a*n+b)*v[-1]-n*(c*n*n+d)*(v[-2] if n>0 else 0)); v.append(nx//(n+1)**3)
    return v
v=seq(1200)
ok1=okm=True; cnt=0
for p in primerange(5,200):
    H2=sum(pow(r*r,-1,p**3) for r in range(1,p//3+1))%p**3
    if (v[p]-6-4*p*p*H2)%p**3: ok1=False
    for m in range(2,6):
        if (v[m*p]-v[m]-m*(4*m-1)*pow(3,-1,p**3)*(v[p]-v[1])*v[m-1])%p**3: okm=False
    cnt+=1
print('primes 5<=p<200:',cnt,'| s18(p)=6+4p^2 H2 mod p^3:',ok1,'| v=0 refinement m<=5:',okm)
ps=[101,103,107,109,113,127,131]
def ratrec(x,M):
    a0,a1=M,x; b0,b1=0,1
    while a1*a1*2>M:
        q=a0//a1; a0,a1=a1,a0-q*a1; b0,b1=b1,b0-q*b1
    return Fr(a1,b1)
for m in range(1,6):
    row=[]
    for j in range(m):
        res=[]
        for p in ps:
            H2=sum(pow(r*r,-1,p) for r in range(1,p//3+1))%p
            B=sum(t(m*p,j*p+r) for r in range(1,p) if 3*(j*p+r)<=m*p)
            res.append((B//p**2)*pow(4*H2,-1,p)%p)
        x,M=crt(ps,res); row.append(ratrec(int(x),int(M)))
    print('m=%d block coefficients (times 4 H2):'%m,row,' sum =',sum(row),' expected',Fr(m*(4*m-1),3)*v[m-1])
