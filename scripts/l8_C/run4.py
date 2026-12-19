import sys; sys.path.insert(0,'.')
from sys3 import *
import pickle, io, contextlib, sympy as sp
xs_=sp.symbols('x')
def gq_of(e):  # sympy Gaussian -> G
    e=sp.nsimplify(sp.expand(e)); re,im=sp.re(e),sp.im(e)
    return (Fr(int(sp.fraction(re)[0]),int(sp.fraction(re)[1])),Fr(int(sp.fraction(im)[0]),int(sp.fraction(im)[1])))
def subs(f,x0):
    v=sp.sympify(f).subs(xs_,x0[0]+sp.I*x0[1]); v=sp.simplify(v)
    if v.has(sp.zoo) or v.has(sp.nan): return None
    return gq_of(v)
def fitL1(y,pm):
    k=('L1',y,pm)
    if k not in FIT:
        if y in (ZERO,ONE): FIT[k]=ZERO
        else:
            pr=primes_of(pm,13,8); r=gfit({p:Lval(1,y,p) for p in pr[:6]},[{p:qval(p) for p in pr[:6]}],pr[:6])
            ok=r is not None and all(gmul(gnum(r[0],p),qval(p),p)==Lval(1,y,p) for p in pr[6:])
            FIT[k]=r[0] if ok else None
    return FIT[k]
def fitL2(xv,pm):
    k=('L2',xv,pm)
    if xv in (ZERO,ONE) or xv in MU: return True
    if k not in FIT:
        pr=primes_of(pm,13,9)
        q2={p:gmul(qval(p),qval(p),p) for p in pr}; l2i={p:Lval(2,G(0,1),p) for p in pr}
        r=gfit({p:Lval(2,xv,p) for p in pr[:6]},[q2,l2i],pr[:6])
        ok=False
        if r:
            a,b=r; ok=all(((gmul(gnum(a,p),q2[p],p)[0]+gmul(gnum(b,p),l2i[p],p)[0])%p,(gmul(gnum(a,p),q2[p],p)[1]+gmul(gnum(b,p),l2i[p],p)[1])%p)==Lval(2,xv,p) for p in pr[6:])
        FIT[k]=r if ok else None
    return FIT[k] is not None
def spec_rel(which,x0,pm,fname=None):
    A,out,const=pickle.load(open(fname or f'formulaC_{which}.pkl','rb'))
    a,b={'Z(x,-1)':(xs_,-1),'Z(x,1)':(xs_,1),'Z(-1,x)':(-1,xs_),'Z(1,x)':(1,xs_)}[which]
    def ev(e): return subs(e,x0)
    xf=frob(x0,pm)
    def mon(j):
        r=ONE
        for _ in range(j): r=gm(r,xf)
        return r
    terms=[]
    for (j,key),c in out.items():
        cc=gm(G(c),mon(j))
        if key[0]=='L3':
            v=ev(key[1]);
            if v is None: return None
            terms.append((cc,L3sym(v)))
        elif key[0]=='L1L2':
            g=key[1]; fv=ev(key[2])
            if fv is None: return None
            lam=ONE if g=='q' else fitL1(ev(xs_) if g=='x' else ev(1+xs_),pm)
            if lam is None or not fitL2(fv,pm): return None
            terms.append((gm(cc,lam),qL2sym(fv,pm)))
        elif key[0]=='L1^3':
            lam=ONE
            for g in key[1]:
                l=ONE if g=='q' else fitL1(ev(xs_) if g=='x' else ev(1+xs_),pm)
                if l is None: return None
                lam=gm(lam,l)
            terms.append((gm(cc,lam),q3w))
        else: raise Exception(key)
    for j,(cb,cq) in const.items():
        terms.append((gm(G(cb),mon(j)),Bsym)); terms.append((gm(G(cq),mon(j)),q3w))
    av=ev(a); bv=ev(b)
    if av is None or bv is None: return None
    return lin((ONE,Zsym(av,bv)),*[(gneg(c),d) for c,d in terms])
def system(pm, extra):
    orb=orbit(); cols=set()
    for x,y in orb: cols|={x,y}
    fits(pm, cols|{ginv(c) for c in cols if c!=ZERO}, cols|{ginv(c) for c in cols if c!=ZERO})
    rels=[];tags=[]
    for (x,y) in orb:
        if y not in (ZERO,ONE): rels.append(sigma_rel(x,y,pm)); tags.append(('sig',x,y))
        if x!=ZERO and y!=ZERO: rels.append(rho_rel(x,y,pm)); tags.append(('rho',x,y))
    with contextlib.redirect_stdout(io.StringIO()): S,allidx=build_full(pm)
    for k in [k for k in allidx if isinstance(k,tuple) and k and isinstance(k[0],str)]:
        r=ident(k)
        if r is not None: rels.append(r); tags.append(('id',k))
    for r,t in extra: rels.append(r); tags.append(t)
    L3args=set(k[1] for r in rels for k in r if isinstance(k,tuple) and k and k[0]=='L3n')
    for z in L3args: rels.append(L3rev(z,pm)); tags.append(('rev',z))
    return S,allidx,rels,tags
def evaluate(S,allidx,rels,tags,pm,checkprimes):
    bad=[t for r,t in zip(rels,tags) if not all(relcheck(r,p) for p in checkprimes)]
    print('class',pm,'relations',len(rels),'failing',len(bad),bad[:10],flush=True)
    good=[r for r,t in zip(rels,tags) if t not in bad]
    nold=len(allidx)
    for r in good:
        for k in r:
            if k not in allidx: allidx[k]=len(allidx)
    for r in good: S.add({allidx[k]:toP(c) for k,c in r.items() if toP(c)})
    pivold=sum(1 for j in S.rows if j<nold)
    inv={v:k for k,v in allidx.items()}
    print(' free after',nold-pivold,[inv[j] for j in range(nold) if j not in S.rows])
    t=target({k:allidx[k] for k in allidx if not (isinstance(k,tuple) and k and isinstance(k[0],str))})
    print(' (C) in span:', not S.reduce(t), flush=True)
    return S,allidx
if __name__=='__main__':
    pm=int(sys.argv[1])
    COL=[G(0,1),G(0,-1),G(2),G(Fr(1,2)),G(1,1),G(1,-1),G(Fr(1,2),Fr(1,2)),G(Fr(1,2),Fr(-1,2))]
    extra=[]
    for which in ('Z(x,-1)','Z(x,1)','Z(-1,x)','Z(1,x)'):
        for x0 in COL:
            r=spec_rel(which,x0,pm)
            if r is not None: extra.append((r,('spec',which,x0)))
    print('specialised relations',len(extra))
    S,allidx,rels,tags=system(pm,extra)
    evaluate(S,allidx,rels,tags,pm,primes_of(pm,13,3))
