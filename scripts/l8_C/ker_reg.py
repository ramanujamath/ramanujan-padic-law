import sys; sys.path.insert(0,'.')
from ker import *
from ker2 import fitBq
import pickle
gens=[x,1-x,1+x,sp.Integer(2)]
A=sorted([a for a in sunit_args(gens) if not a.is_number],key=str)
def reg(f,a):
    v=sp.simplify(sp.sympify(f).subs(x,a)); return v.is_finite
Areg=[f for f in A if reg(f,0) and reg(f,1)]
print(len(Areg),Areg)
primes=[1009,1013,1019,1021,1031,1033,1039,1049,1051,1061]
NM=int(sys.argv[1]) if len(sys.argv)>1 else 4
B=kernel_basis(Areg,NM,primes,use_products=True)
nk=B[primes[0]][0]; free=B[primes[0]][1]
assert all(B[p][1]==free for p in primes)
rels=[]; nbad=0
for i,f in enumerate(free):
    keys=set().union(*[set(B[p][2][i]) for p in primes]); rel={}
    for j in keys:
        if nk[j][0]=='mon':
            fb=fitBq({p:B[p][2][i].get(j,0) for p in primes},primes)
            if fb is None: nbad+=1
            rel[('const',nk[j][1])]=fb
        else:
            v=crt_rr({p:B[p][2][i].get(j,0) for p in primes})
            if v is None or v.denominator>10**5: nbad+=1
            if v: rel[nk[j]]=v
    rels.append(rel)
print('kernel',len(rels),'bad',nbad)
pickle.dump((Areg,rels),open(f'kernel_reg_{NM}.pkl','wb'))
