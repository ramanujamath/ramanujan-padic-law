import sys; sys.path.insert(0,'.')
from ker_test import *
from sunits import x
A,K=pickle.load(open(sys.argv[1] if len(sys.argv)>1 else 'kernel_full.pkl','rb'))
def spec_full(rel,x0,pm):
    xf=frob(x0,pm); terms=[]
    def mon(j):
        m=ONE
        for _ in range(j): m=gm(m,xf)
        return m
    for key,c in rel.items():
        if key[0]=='const':
            j=key[1]; cb,cq=c; terms.append((gm(G(cb),mon(j)),Bsym)); terms.append((gm(G(cq),mon(j)),q3w)); continue
        j,k=key; cc=gm(G(c),mon(j))
        if k[0]=='L3':
            v=subs(k[1],x0)
            if v is None: return None
            terms.append((cc,L3sym(v)))
        elif k[0]=='L1L2':
            g=k[1]; fv=subs(k[2],x0)
            if fv is None: return None
            lam=ONE if g=='q' else fitL1(subs(x,x0) if g=='x' else subs(1+x,x0),pm)
            if lam is None or not fitL2(fv,pm): return None
            terms.append((gm(cc,lam),qL2sym(fv,pm)))
        elif k[0]=='L1^3':
            lam=ONE
            for g in k[1]:
                l=ONE if g=='q' else fitL1(subs(x,x0) if g=='x' else subs(1+x,x0),pm)
                if l is None: return None
                lam=gm(lam,l)
            terms.append((gm(cc,lam),q3w))
    return lin(*terms)
if __name__=='__main__':
    from sunits import x
    for pm in (1,3):
        ex=[(i,r) for i,r in ((i,spec_full(k,G(0,1),pm)) for i,k in enumerate(K)) if r]
        pr=primes_of(pm,13,2)
        bad=[i for i,r in ex if not all(relcheck(r,p) for p in pr)]
        print(pm,'specs',len(ex),'invalid',bad)
        exr=[r for i,r in ex if i not in bad]
        print(pm,'Zxm1+kernel@i',test2(pm,exr,specs=('Zxm1',)),' min Zx1 too',test2(pm,exr),flush=True)
