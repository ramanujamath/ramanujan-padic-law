import sys; sys.path.insert(0,'.')
from y_modp import *
from lattice import relations
from sunit import basis
from sympy import primerange
from fractions import Fraction as Fr
def q(l,p): return (pow(l,p-1,p*p)-1)//p % p
def Li2(t,p):
    tt=md(t,p); s=0; tk=1
    for k in range(1,p):
        tk=tk*tt%p; s+=tk*pow(k*k,-1,p)
    return s%p
name=sys.argv[1]; S=[int(a) for a in sys.argv[2].split(',')]; npr=int(sys.argv[3])
extra=[Fr(x) for x in sys.argv[4].split(',')] if len(sys.argv)>4 and sys.argv[4] else []
A,B,z=SERIES[name]
pts,_=basis(S,3000); pts=[t for t in pts if t!=-1]+extra
ps=[p for p in primerange(29,5000) if all(Fr(x).numerator%p and Fr(x).denominator%p for x in [A,B,z]+pts+[1-t for t in pts])][:npr]
labels=['Y','u','chiE']+[f'q{l}q{m}' for i,l in enumerate(S) for m in S[i:]]+[f'Li2({v})' for v in pts]+[f'q{l}' for l in S]
cols=[[] for _ in labels]
for p in ps:
    sg=sigma_dual(p); chi=1 if p%4==1 else -1
    E=chi*pow(4,-1,p)*euler_mod(p)%p
    T1,Y=YT(p,name,sg)
    qs=[q(l,p) for l in S]
    row=[Y,T1,chi*E%p]+[qs[i]*qs[j]%p for i in range(len(qs)) for j in range(i,len(qs))]+[Li2(v,p) for v in pts]+qs
    for c,x in zip(cols,row): c.append(x)
print(len(labels),'basis,',len(ps),'primes')
rels=relations(cols,ps,nshow=1000)
for v in rels:
    if v[0]: print('Y-REL',{labels[i]:v[i] for i in range(len(v)) if v[i]})
print('relations without Y:',sum(1 for v in rels if not v[0]))
