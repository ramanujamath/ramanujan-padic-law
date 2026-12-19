import sys
sys.argv=[sys.argv[0]]
from fractions import Fraction as Fr
exec(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'conjB_find_eta.py')).read().split("for fam in")[0])
import sympy as sp
fq,t=series(11,3,-1)
# Rogers-Ramanujan: r^5 = q prod (1-q^n)^{5 (n/5)}
Nq=N
rr=[Fr(0)]*Nq; rr[0]=Fr(1)
def mulp(A,B): return [sum(A[i]*B[k-i] for i in range(k+1)) for k in range(Nq)]
for n in range(1,Nq):
    e=5*int(sp.legendre_symbol(n,5)) if n%5 else 0
    fac=[Fr(0)]*Nq; fac[0]=Fr(1)
    # (1-q^n)^e
    if e>0:
        for _ in range(e):
            fac=mulp(fac,[Fr(1) if k==0 else (Fr(-1) if k==n else Fr(0)) for k in range(Nq)])
    elif e<0:
        geo=[Fr(1) if k%n==0 else Fr(0) for k in range(Nq)]
        for _ in range(-e): fac=mulp(fac,geo)
    rr=mulp(rr,fac)
r5=[Fr(0)]+rr[:Nq-1]
print('t == r^5:', t==r5, [str(x) for x in t[:8]],[str(x) for x in r5[:8]])
print('t == -r^5(-q)?', t==[(-1)**(k+1)*r5[k] for k in range(Nq)])
# f vs weight-1 Eisenstein for Gamma1(5): basis  sum_{n} (sum_{d|n} psi(d)) q^n, (sum psi(n/d)) for psi mod 5 odd (order 4)
import cmath
I=sp.I
def psi(n): return [0,1,I,-I,-1][n%5]
def ser(fun): return [sp.Integer(0)]+[sp.nsimplify(sum(fun(n,d) for d in sp.divisors(n))) for n in range(1,Nq)]
A1=ser(lambda n,d: psi(d)); A2=ser(lambda n,d: psi(n//d)); B1=ser(lambda n,d: sp.conjugate(psi(d))); B2=ser(lambda n,d: sp.conjugate(psi(n//d)))
one=[sp.Integer(1)]+[sp.Integer(0)]*(Nq-1)
M=sp.Matrix([[one[n],A1[n],A2[n],B1[n],B2[n]] for n in range(Nq)]); v=sp.Matrix([sp.Rational(x.numerator,x.denominator) for x in fq])
sol,par=M.gauss_jordan_solve(v); print('f = ',[sp.simplify(x) for x in sol])
