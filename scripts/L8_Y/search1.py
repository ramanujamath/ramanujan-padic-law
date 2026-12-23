import sys; sys.path.insert(0,'.')
from y_modp import *
from lattice import relations
from sympy import primerange
from fractions import Fraction as Fr
def q(l,p): return (pow(l,p-1,p*p)-1)//p % p
def Li2(t,p):
    tt=md(t,p); s=0; tk=1
    for k in range(1,p):
        tk=tk*tt%p; s+=tk*pow(k*k,-1,p)
    return s%p
name=sys.argv[1]; primesl=[int(a) for a in sys.argv[2].split(',')]
dil = sys.argv[3] if len(sys.argv)>3 else ''
A,B,z=SERIES[name]
pts=[]
if dil:
    t=32*z
    base=[t,t/2,t-1,t/(2-t)]
    for lam in base:
        for f in (lambda l:l, lambda l:1-l, lambda l:1/l, lambda l:1/(1-l), lambda l:l/(l-1), lambda l:(l-1)/l):
            v=f(lam)
            if v not in pts and v not in (0,1): pts.append(v)
    if dil=='few': pts=pts[:int(sys.argv[4])]
ps=[p for p in primerange(29,2000) if all(Fr(x).numerator%p and Fr(x).denominator%p for x in [A,B,z]+pts)][:int(sys.argv[5]) if len(sys.argv)>5 else 120]
labels=['Y','u','chiE']+[f'q{l}' for l in primesl]+[f'q{l}q{m}' for i,l in enumerate(primesl) for m in primesl[i:]]+[f'Li2({v})' for v in pts]
cols=[[] for _ in labels]
for p in ps:
    sg=sigma_dual(p); chi=1 if p%4==1 else -1
    E=chi*pow(4,-1,p)*euler_mod(p)%p
    T1,Y=YT(p,name,sg)
    qs=[q(l,p) for l in primesl]
    row=[Y,T1,chi*E%p]+qs+[qs[i]*qs[j]%p for i in range(len(qs)) for j in range(i,len(qs))]+[Li2(v,p) for v in pts]
    for c,x in zip(cols,row): c.append(x)
print(len(labels),'basis,',len(ps),'primes')
for v in relations(cols,ps,nshow=1000):
    if len(sys.argv)>6 and v[0]==0: continue
    print({labels[i]:v[i] for i in range(len(v)) if v[i]})
