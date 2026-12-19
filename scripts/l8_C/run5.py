import sys; sys.path.insert(0,'.')
from run4 import *
import itertools
COL=[G(0,1),G(0,-1),G(2),G(Fr(1,2)),G(1,1),G(1,-1),G(Fr(1,2),Fr(1,2)),G(Fr(1,2),Fr(-1,2))]
for pm in (1,3):
    allspec=[]
    for which in ('Z(x,-1)','Z(x,1)','Z(-1,x)','Z(1,x)'):
        for x0 in COL:
            r=spec_rel(which,x0,pm)
            if r is not None: allspec.append((r,('spec',which,x0)))
    print(pm,[t[1:] for _,t in allspec])
    base=None
    def test(sub):
        S,allidx,rels,tags=system(pm,sub)
        for r in rels:
            for k in r:
                if k not in allidx: allidx[k]=len(allidx)
        for r in rels: S.add({allidx[k]:toP(c) for k,c in r.items() if toP(c)})
        t=target({k:allidx[k] for k in allidx if not (isinstance(k,tuple) and k and isinstance(k[0],str))})
        return not S.reduce(t)
    for k in range(1,3):
        for sub in itertools.combinations(allspec,k):
            if test(list(sub)): print(' sufficient:',[t[1:] for _,t in sub],flush=True)
