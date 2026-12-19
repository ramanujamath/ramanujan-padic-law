import sys; sys.path.insert(0,'.')
from ker_min import *
import pickle
A,K=pickle.load(open('kernel_full_4.pkl','rb'))
PAIR=(138,281)
def test3(pm,use,r2=True,d1w3=True,pair=PAIR):
    old=core.std_extra
    core.std_extra=lambda pm_: old(pm_, r2=r2, d1w3=d1w3); final4.std_extra=core.std_extra
    with contextlib.redirect_stdout(io.StringIO()): S,allidx=build_full(pm,use=use)
    core.std_extra=old; final4.std_extra=old
    orb=orbit(); cols=set()
    for x0,y0 in orb: cols|={x0,y0}
    fits(pm, cols|{ginv(c) for c in cols if c!=ZERO}, cols|{ginv(c) for c in cols if c!=ZERO})
    rels=[]
    for (a,b) in orb:
        if b not in (ZERO,ONE): rels.append(sigma_rel(a,b,pm))
        if a!=ZERO and b!=ZERO: rels.append(rho_rel(a,b,pm))
    for k in [k for k in allidx if isinstance(k,tuple) and k and isinstance(k[0],str)]:
        r=ident(k)
        if r: rels.append(r)
    rels.append(spec_rel('Z(x,-1)',G(0,1),pm,'formula_min_Zxm1.pkl'))
    rels+=[spec_full(K[i],G(0,1),pm) for i in pair]
    for z in set(k[1] for r in rels for k in r if isinstance(k,tuple) and k and k[0]=='L3n'): rels.append(L3rev(z,pm))
    for r in rels:
        for k in r:
            if k not in allidx: allidx[k]=len(allidx)
    for r in rels: S.add({allidx[k]:toP(c) for k,c in r.items() if toP(c)})
    t=target({k:allidx[k] for k in allidx if not (isinstance(k,tuple) and k and isinstance(k[0],str))})
    return not S.reduce(t)
if __name__=='__main__':
    full=('landen','gu','mt10','R','M8')
    for pm in (1,3):
        print(pm,'full',test3(pm,full),'none',test3(pm,()),'none,no r2,no d1w3',test3(pm,(),False,False),flush=True)
        for u in full: print(pm,'only',u,test3(pm,(u,),False,False),flush=True)
