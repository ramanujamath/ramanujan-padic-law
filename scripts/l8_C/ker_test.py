import sys; sys.path.insert(0,'.')
from run6 import *
import pickle
A,K=pickle.load(open('kernel_L3.pkl','rb'))
print('mon in kernel:',[i for i,r in enumerate(K) if any(k[0]=='mon' for k in r)])
def spec_pure(rel,x0,pm):
    xf=frob(x0,pm); terms=[]
    for (j,key),c in rel.items():
        if j=='mon': return None
        v=subs(key[1],x0)
        if v is None: return None
        m=ONE
        for _ in range(j): m=gm(m,xf)
        terms.append((gm(G(c),m),L3sym(v)))
    return lin(*terms)
def test2(pm,extra_rels,files=('formula_min_Zxm1.pkl','formula_min_Zx1.pkl'),use=('landen','gu','mt10','R','M8'),specs=('Zxm1','Zx1')):
    with contextlib.redirect_stdout(io.StringIO()): S,allidx=build_full(pm,use=use)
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
    rels+=extra_rels
    for z in set(k[1] for r in rels for k in r if isinstance(k,tuple) and k and k[0]=='L3n'): rels.append(L3rev(z,pm))
    for r in rels:
        for k in r:
            if k not in allidx: allidx[k]=len(allidx)
    for r in rels: S.add({allidx[k]:toP(c) for k,c in r.items() if toP(c)})
    t=target({k:allidx[k] for k in allidx if not (isinstance(k,tuple) and k and isinstance(k[0],str))})
    return not S.reduce(t)
if __name__=='__main__':
    for pm in (1,3):
        ex=[r for r in (spec_pure(k,G(0,1),pm) for k in K) if r]
        ex2=[r for r in (spec_pure(k,G(0,-1),pm) for k in K) if r]
        pr=primes_of(pm,13,2)
        print(pm,'kernel specs valid',all(relcheck(r,p) for r in ex+ex2 for p in pr))
        print(pm,'min+min+kernel@i',test2(pm,ex),' +kernel@±i',test2(pm,ex+ex2),' Zxm1+kernel only',test2(pm,ex+ex2,specs=('Zxm1',)),flush=True)
