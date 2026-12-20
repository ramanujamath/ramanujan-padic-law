"""(17,6,72): lattice search (PARI/GP qflll) for the p^3 digit of F_p - 6 - 5(p/3)p^2 B_{p-2}(1/3) over 23<=p<260 in the span of
B_{p-3}, Fermat quotients q_p(2), q_p(3) (products up to degree 3), (p/3)B_{p-2}(1/3) times them, (p/3)B_{2p-3}(1/3), E_{p-3}, B_{p-2}(1/4).
Result (2026-12-20): no small rational combination (the shortest vectors have 6-7 digit denominators)."""
import sympy as sp
from functools import reduce
primes=list(sp.primerange(23,260))
def Fp(p):
    u=[1,6]
    for n in range(2,p+1): u.append(((17*n*n-17*n+6)*u[-1]-72*(n-1)**2*u[-2])//(n*n))
    return u[p]
def md(x,p,k=1):
    x=sp.Rational(x); return int(sp.numer(x))*pow(int(sp.denom(x)),-1,p**k)%p**k
data=[]
for p in primes:
    chi=sp.jacobi_symbol(p,3); B1=sp.bernoulli(p-2,sp.Rational(1,3)); B3=sp.bernoulli(p-3)
    t=(sp.Rational(Fp(p))-6-5*chi*p*p*B1)
    c=md(t/p**3,p)
    q2=(pow(2,p-1,p*p)-1)//p%p; q3=(pow(3,p-1,p*p)-1)//p%p
    b1=md(B1,p); b3=md(B3,p); b1b=md(sp.bernoulli(2*p-3,sp.Rational(1,3)),p)
    basis={'B3':b3,'chi q2 B1':chi*q2*b1,'chi q3 B1':chi*q3*b1,'q2^3':q2**3,'q3^3':q3**3,'q2^2q3':q2*q2*q3,'q2q3^2':q2*q3*q3,'chi B_{2p-3}(1/3)':chi*b1b,'chi B1':chi*b1,'E_{p-3}':md(sp.euler(p-3),p),'m1 E_{p-3}':sp.jacobi_symbol(-1,p)*md(sp.euler(p-3),p),'B_{p-2}(1/4)':md(sp.bernoulli(p-2,sp.Rational(1,4)),p),'chi q2^2':chi*q2*q2,'chi q3^2':chi*q3*q3,'chi q2q3':chi*q2*q3}
    data.append((p,c,basis))
names=list(data[0][2])
# solve mod product of primes with rational reconstruction: use first len(names)+? primes as system? unknowns rational: do CRT on least squares - simpler: use LLL lattice
M=reduce(lambda a,b:a*b,[d[0] for d in data])
# build lattice: find integer vector (x_1..x_k, x0) with x0*c_p - sum x_i b_i == 0 mod p for all p
import itertools
from sympy import Matrix
k=len(names)
# CRT combine each column
def crt(vals):
    return sp.ntheory.modular.crt([d[0] for d in data],vals)[0]
C=crt([d[1]%d[0] for d in data]); Bs=[crt([d[2][n]%d[0] for d in data]) for n in names]
W=10**40
rows=[]
rows.append([1]+[0]*k+[W*C%(W*M)])
for i in range(k): rows.append([0]+[1 if j==i else 0 for j in range(k)]+[(-W*Bs[i])%(W*M)])
rows.append([0]*(k+1)+[W*M])
from sympy.matrices.normalforms import hermite_normal_form
import subprocess
open('lat.txt','w').write(repr(rows))
if False:
    from fpylll import IntegerMatrix, LLL
    A=IntegerMatrix.from_matrix(rows); LLL.reduction(A)
    print('fpylll'); red=[list(A[i]) for i in range(A.nrows)]
else:
    from lllgp import lll_rows; red=lll_rows(rows)
for r in red[:4]:
    if r[-1]==0 and r[0]!=0: print({n:sp.Rational(-r[i+1],r[0]) for i,n in enumerate(names)} , 'x0=',r[0])
