import sys; sys.path.insert(0,'.')
from cert_C import *
from ker2_test import spec_full
import pickle, json
A_,K=pickle.load(open('kernel_full_4.pkl','rb'))
PAIR=(138,281)
names=fam_names[:-1]+['kerA','kerB']
for pm in (1,3):
    F=families(pm)
    F['kerA']=[spec_full(K[PAIR[0]],G(0,1),pm)]; F['kerB']=[spec_full(K[PAIR[1]],G(0,1),pm)]
    L3a=set(k[1] for f in F.values() for r in f for k in r if isinstance(k,tuple) and k and k[0]=='L3n')
    F['L3rev']=[L3rev(z,pm) for z in L3a]
    pr=primes_of(pm,13,2)
    for f in ('sigma','rho','ident','specZxm1','kerA','kerB','L3rev'):
        assert all(relcheck(r,p) for r in F[f] for p in pr), f
    rels=[r for f in names for r in F[f]]; tag=[f for f in names for r in F[f]]
    res=find_certificate(rels,C_target())
    print('class',pm,'certificate mod P:',res is not None,flush=True)
    if not res: continue
    lam,P,I=res
    lam_ex={k:gauss_rr(c,P,I) for k,c in lam.items()}
    ok=all(v is not None for v in lam_ex.values()) and verify(rels,C_target(),lam_ex)
    used={}
    for k in lam_ex: used[tag[k]]=used.get(tag[k],0)+1
    print(' exact over Q(i):',ok,' relations used',len(lam_ex),used,flush=True)
    pickle.dump((rels,tag,lam_ex),open(f'cert_C_{pm}.pkl','wb'))
