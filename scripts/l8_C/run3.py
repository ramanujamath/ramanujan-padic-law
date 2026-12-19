import sys; sys.path.insert(0,'.')
from sys3 import *
import io,contextlib
orb=orbit(); print('orbit pairs',len(orb))
cols=set()
for x,y in orb: cols|={x,y}
for pm in (1,3):
    fits(pm, cols|{ginv(c) for c in cols if c!=ZERO}, cols|{ginv(c) for c in cols if c!=ZERO})
    print('fits',pm,{(k[0],str(k[1])):v for k,v in FIT.items() if k[2]==pm})
    rels=[];tags=[]
    for (x,y) in orb:
        if y not in (ZERO,ONE): rels.append(sigma_rel(x,y,pm)); tags.append(('sig',x,y))
        if x!=ZERO and y!=ZERO: rels.append(rho_rel(x,y,pm)); tags.append(('rho',x,y))
    with contextlib.redirect_stdout(io.StringIO()): S,allidx=build_full(pm)
    oldkeys=[k for k in allidx if isinstance(k,tuple) and k and isinstance(k[0],str)]
    for k in oldkeys:
        r=ident(k)
        if r is not None: rels.append(r); tags.append(('id',k))
    L3args=set(k[1] for r in rels for k in r if isinstance(k,tuple) and k and k[0]=='L3n')
    for z in L3args: rels.append(L3rev(z,pm)); tags.append(('rev',z))
    pr=primes_of(pm,13,3)
    bad=[t for r,t in zip(rels,tags) if not all(relcheck(r,p) for p in pr)]
    print('class',pm,'relations',len(rels),'failing',len(bad),bad[:8],flush=True)
    good=[r for r,t in zip(rels,tags) if t not in bad]
    nold=len(allidx); freeold0=nold-len(S.rows)
    for r in good:
        for k in r:
            if k not in allidx: allidx[k]=len(allidx)
    for r in good:
        S.add({allidx[k]:toP(c) for k,c in r.items() if toP(c)})
    pivold=sum(1 for j in S.rows if j<nold)
    inv={v:k for k,v in allidx.items()}
    print(' old symbols',nold,'free before',freeold0,'free after',nold-pivold, [inv[j] for j in range(nold) if j not in S.rows])
    t=target({k:allidx[k] for k in allidx if not (isinstance(k,tuple) and k and isinstance(k[0],str))})
    print(' (C) in span:', not S.reduce(t), ' new symbols',len(allidx)-nold,flush=True)
