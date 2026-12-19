import sys; sys.path.insert(0,'.')
import io,contextlib
from run4 import *
import exact
from exact import relations, halfrange_exact, orbit_exact, landen_exact, find_certificate, gauss_rr, verify
def C_target():
    d={}
    for e in (1,3):
        exact.addrel(d,((2,e),(1,0)),G(6)); exact.addrel(d,((3,e),),G(6))
        exact.addrel(d,((2,e),(1,2)),G(-2)); exact.addrel(d,((3,(e+2)%4),),G(-2))
    exact.addrel(d,((2,0),(1,0)),G(Fr(-17,8)))
    return d
fam_names=['base','halfrange','orbit','landen','sigma','rho','ident','L3rev','specZxm1','specZx1']
def families(pm):
    orb=orbit(); cols=set()
    for x0,y0 in orb: cols|={x0,y0}
    fits(pm, cols|{ginv(c) for c in cols if c!=ZERO}, cols|{ginv(c) for c in cols if c!=ZERO})
    F={}
    F['base']=relations(pm)[3]; F['halfrange']=halfrange_exact(); F['orbit']=orbit_exact(pm); F['landen']=landen_exact(pm)
    F['sigma']=[sigma_rel(a,b,pm) for a,b in orb if b not in (ZERO,ONE)]
    F['rho']=[rho_rel(a,b,pm) for a,b in orb if a!=ZERO and b!=ZERO]
    keys=set()
    for f in ('orbit','landen','sigma','rho'):
        for r in F[f]: keys|={k for k in r if isinstance(k,tuple) and k and isinstance(k[0],str)}
    F['ident']=[r for r in (ident(k) for k in keys if k[0] in ('L3','T12','P','U','Uc')) if r]
    F['specZxm1']=[spec_rel('Z(x,-1)',G(0,1),pm,'formula_min_Zxm1.pkl')]
    F['specZx1']=[spec_rel('Z(x,1)',G(0,1),pm,'formula_min_Zx1.pkl')]
    L3a=set(k[1] for f in F.values() for r in f for k in r if isinstance(k,tuple) and k and k[0]=='L3n')
    F['L3rev']=[L3rev(z,pm) for z in L3a]
    return F
if __name__=='__main__':
    import json
    for pm in (1,3):
        F=families(pm)
        pr=primes_of(pm,13,2)
        for f in ('sigma','rho','ident','specZxm1','specZx1','L3rev'):
            assert all(relcheck(r,p) for r in F[f] for p in pr), f
        rels=[r for f in fam_names for r in F[f]]
        tag=[f for f in fam_names for r in F[f]]
        res=find_certificate(rels,C_target())
        print('class',pm,'certificate mod P:',res is not None,flush=True)
        if not res: continue
        lam,P,I=res
        lam_ex={k:gauss_rr(c,P,I) for k,c in lam.items()}
        ok=all(v is not None for v in lam_ex.values()) and verify(rels,C_target(),lam_ex)
        used={}
        for k in lam_ex: used[tag[k]]=used.get(tag[k],0)+1
        print(' exact over Q(i):',ok,' relations used',len(lam_ex),used,flush=True)
