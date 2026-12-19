import sys; sys.path.insert(0,'.')
from fp2 import *
def check_rel(rel, p, target=None):
    """rel: {(j,key):c} and {('const',j):(cB,cq)}; target (a,b) means Z(a,b) - rel == 0, else rel == 0"""
    args=set()
    for k in rel:
        if k[0]=='const': continue
        kk=k[1]
        if kk[0]=='L3': args.add(kk[1])
        if kk[0]=='L1L2': args.add(kk[2])
    X=points(p,sorted(args,key=str)); Bv,q=consts(p)
    def arg(f):
        n,d=evalrat(f,X,p); return n*d.inv()
    L1={'x':Li(1,X,p),'1+x':Li(1,X+1,p)}
    Xb=X.conj()
    one=GV(np.ones_like(X.re),np.zeros_like(X.re),p)
    def mon(j):
        r=one
        for _ in range(j): r=r*Xb
        return r
    tot=GV(np.zeros_like(X.re),np.zeros_like(X.re),p)
    if target: tot=Zv(arg(target[0]),arg(target[1]),p)
    sgn=-1 if target else 1
    c2={}
    for k,c in rel.items():
        if k[0]=='const':
            cb,cq=c; tot=tot+mon(k[1])*((sgn*(ratc(cb,p)*Bv+ratc(cq,p)*q**3))%p); continue
        j,key=k; cv=sgn*ratc(c,p)%p
        if key[0]=='L3': v=Li(3,arg(key[1]),p)
        elif key[0]=='L1L2':
            f=key[2]
            if f not in c2: c2[f]=Li(2,arg(f),p)
            v=c2[f]*(q if key[1]=='q' else L1[key[1]])
        elif key[0]=='L1^3':
            v=one
            for g in key[1]: v=v*(q if g=='q' else L1[g])
        tot=tot+v*mon(j)*cv
    return int(np.sum(~tot.iszero())), len(X.re)
if __name__=='__main__':
    import pickle
    A,out,cst=pickle.load(open('formula_min_Zxm1.pkl','rb'))
    rel=dict(out); 
    for j,(cb,cq) in cst.items(): rel[('const',j)]=(cb,cq)
    A2,K=pickle.load(open('kernel_full_4.pkl','rb'))
    for p in (43,47,59):
        print(p,'D1 nonzero/points',check_rel(rel,p,(x,sp.Integer(-1))),'D2(138)',check_rel(K[138],p),'D2(281)',check_rel(K[281],p),flush=True)
