import sys; sys.path.insert(0,'.')
from ker2_test import *
import itertools
def base_space(pm,files=('formula_min_Zxm1.pkl',)):
    with contextlib.redirect_stdout(io.StringIO()): S,allidx=build_full(pm)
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
    rels.append(spec_rel('Z(x,-1)',G(0,1),pm,files[0]))
    return S,allidx,rels
if __name__=='__main__':
    A,K=pickle.load(open('kernel_full_4.pkl','rb'))
    for pm in (1,3):
        S,allidx,rels=base_space(pm)
        ex=[(i,r) for i,r in ((i,spec_full(k,G(0,1),pm)) for i,k in enumerate(K)) if r]
        allr=rels+[r for _,r in ex]
        L3a=set(k[1] for r in allr for k in r if isinstance(k,tuple) and k and k[0]=='L3n')
        rels+= [L3rev(z,pm) for z in L3a]
        for r in rels+[r for _,r in ex]:
            for k in r:
                if k not in allidx: allidx[k]=len(allidx)
        for r in rels: S.add({allidx[k]:toP(c) for k,c in r.items() if toP(c)})
        t=target({k:allidx[k] for k in allidx if not (isinstance(k,tuple) and k and isinstance(k[0],str))})
        r0=S.reduce(t); print(pm,'residual size',len(r0))
        red=[(i,S.reduce({allidx[k]:toP(c) for k,c in r.items() if toP(c)})) for i,r in ex]
        red=[(i,v) for i,v in red if v]
        print(pm,'nonzero reduced kernel specs',len(red),flush=True)
        def inspan(vs):
            T=core.Space(0)
            for v in vs: T.add(dict(v))
            return not T.reduce(dict(r0))
        sols=[]
        for i,v in red:
            if inspan([v]): sols.append((i,))
        print(pm,'single sufficient:',sols[:20],flush=True)
        if not sols:
            for (i,v),(j,w) in itertools.combinations(red,2):
                if inspan([v,w]): sols.append((i,j))
            print(pm,'pairs sufficient:',len(sols),sols[:20],flush=True)
        pickle.dump(sols,open(f'ker_sols_{pm}.pkl','wb'))
