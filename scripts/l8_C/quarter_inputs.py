import sys; sys.path.insert(0,'.')
from pfit import *
primes=list(sp.primerange(13,90))
def test(name,k,tgt,cands):
    vals={p:[tgt(consts(p),p)]+[c(consts(p),p) for _,c in cands] for p in primes}
    rels=relation(vals,k)
    good=[r for r in rels if r[0]!=0 and max(map(abs,r))<10**5]
    print(name, [(r[0],[(cands[j-1][0],r[j]) for j in range(1,len(r)) if r[j]]) for r in good[:2]], flush=True)
P=lambda e: (lambda c,p: Fr(p)**e)
cands3=[('Q',lambda c,p:c['Q']),('pQ2',lambda c,p:p*c['Q']**2),('p2Q3',lambda c,p:p*p*c['Q']**3),('p2B',lambda c,p:p*p*c['B']),
        ('p chiE',lambda c,p:p*c['chi']*c['E']),('p2 chiQE',lambda c,p:p*p*c['chi']*c['Q']*c['E']),('p chiE2',lambda c,p:p*c['chi']*c['E2']),('p2B2',lambda c,p:p*p*c['B2'])]
test('H_h mod p^3',3,lambda c,p:c['Hh1'],cands3)
test('H_[p/4] mod p^3',3,lambda c,p:c['Hf1'],cands3)
cands2=[('chiE',lambda c,p:c['chi']*c['E']),('chiE2',lambda c,p:c['chi']*c['E2']),('pB',lambda c,p:p*c['B']),('pB2',lambda c,p:p*c['B2']),('p chiQE',lambda c,p:p*c['chi']*c['Q']*c['E']),('pQ3',lambda c,p:p*c['Q']**3),('Q2',lambda c,p:c['Q']**2),('pQ',lambda c,p:p*c['Q'])]
test('H2_h mod p^2',2,lambda c,p:c['Hh2'],cands2)
test('H2_[p/4] mod p^2',2,lambda c,p:c['Hf2'],cands2)
