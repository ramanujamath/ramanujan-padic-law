import sys; sys.path.insert(0,'.')
import io,contextlib
from run4 import *
import final4, core
def test(pm,use,r2=True,d1w3=True,specs=('Zxm1','Zx1'),files=('formula_min_Zxm1.pkl','formula_min_Zx1.pkl')):
    old=core.std_extra
    core.std_extra=lambda pm_: old(pm_, r2=r2, d1w3=d1w3)
    final4.std_extra=core.std_extra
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
    if 'Zxm1' in specs: rels.append(spec_rel('Z(x,-1)',G(0,1),pm,files[0]))
    if 'Zx1' in specs: rels.append(spec_rel('Z(x,1)',G(0,1),pm,files[1]))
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
        print(pm,'big both',test(pm,full,files=('formulaC_Z(x,-1).pkl','formulaC_Z(x,1).pkl')))
        print(pm,'big m1 + min 1',test(pm,full,files=('formulaC_Z(x,-1).pkl','formula_min_Zx1.pkl')))
        print(pm,'min m1 + big 1',test(pm,full,files=('formula_min_Zxm1.pkl','formulaC_Z(x,1).pkl')))
