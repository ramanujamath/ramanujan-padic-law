"""Mod p^4 law for the rational Ramanujan series for 1/pi in the families s=2,3,4:
   S(p) = sum_{n<p} (B n + A) a_n z^n  ==  A chi(p) p + c p^3 L(3-p, chi)   (mod p^4),
with a_n = (1/2)_n(1/s)_n(1-1/s)_n / n!^3, chi = chi_D the odd quadratic character in law_table.csv.
Checks every row of law_table.csv for primes 7 <= p < PMAX (default 140), skipping primes dividing z, A, D or c.
L(3-p, chi_D) = -B_{p-2,chi}/(p-2), generalized Bernoulli number (B_1 = -1/2).  Pure Python + sympy.
NOTE: in this script B is the SLOPE and A the CONSTANT TERM, the reverse of the manuscript.
scripts/check_manuscript.py repeats these checks in the manuscript's notation.
"""
import csv, sys, math, sympy as sp
from fractions import Fraction as Fr
PMAX=int(sys.argv[1]) if len(sys.argv)>1 else 140
fam={'(1/2)^3':(Fr(1,2),)*3,'(1/2)(1/3)(2/3)':(Fr(1,2),Fr(1,3),Fr(2,3)),'(1/2)(1/4)(3/4)':(Fr(1,2),Fr(1,4),Fr(3,4))}
_B={}
def bern(k):
    if k not in _B:
        b=sp.bernoulli(k); _B[k]=Fr(-1,2) if k==1 else Fr(int(b.p),int(b.q))
    return _B[k]
def L(D,p):
    k=p-2; f=abs(D)
    tot=sum(sp.kronecker_symbol(D,a)*sum(math.comb(k,j)*bern(j)*Fr(a,f)**(k-j) for j in range(k+1)) for a in range(1,f+1))
    return -f**(k-1)*tot/k
def vp(x,p):
    if x==0: return 99
    a,b,v=x.numerator,x.denominator,0
    while a%p==0: a//=p; v+=1
    while b%p==0: b//=p; v-=1
    return v
for r in csv.DictReader(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','data','law_table.csv'))):
    a,b,c3=fam[r['family']]; z=Fr(r['z']); Bc,Ac=map(int,r['polynomial'].replace('n','').split('+')); D=int(r['chi=psi (disc)']); c=Fr(r['c'])
    bad=set(sp.primefactors(z.numerator*z.denominator*abs(D)*Ac*c.numerator*c.denominator))|{2,3,5}
    good=fail=0
    for p in sp.primerange(7,PMAX):
        if p in bad: continue
        t=Fr(1); S=Fr(0)
        for n in range(p): S+=t*(Bc*n+Ac); t*=(a+n)*(b+n)*(c3+n)/Fr((n+1)**3)*z
        if vp(S-(Ac*sp.kronecker_symbol(D,p)*p+c*p**3*L(D,p)),p)>=4: good+=1
        else: fail+=1
    print(r['label'],r['polynomial'],r['z'],'D=',D,'c=',c,' holds for',good,'primes, fails for',fail)
