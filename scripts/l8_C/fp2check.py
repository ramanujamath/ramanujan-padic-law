import sys; sys.path.insert(0,'.')
from fp2 import *
TG={'Z(x,-1)':(x,-1),'Z(x,1)':(x,1),'Z(-1,x)':(sp.Integer(-1),x),'Z(1,x)':(sp.Integer(1),x)}
def check(which,p,mode):
    A,out,const=pickle.load(open(f'formulaC_{which}.pkl','rb'))
    X=points(p,A); Bv,q=consts(p)
    def arg(f):
        n,d=evalrat(f,X,p); return n*d.inv()
    L1={'q':None,'x':Li(1,X,p),'1+x':Li(1,X+1,p)}
    a,b=TG[which]; tot=Zv(arg(a),arg(b),p)
    Xm=X.conj() if mode=='frob' else X
    def mon(j):
        r=GV(np.ones_like(X.re),np.zeros_like(X.re),p)
        for _ in range(j): r=r*Xm
        return r
    cacheL2={}
    for (j,key),c in out.items():
        cv=ratc(c,p)
        if key[0]=='L3': v=Li(3,arg(key[1]),p)
        elif key[0]=='L1L2':
            f=key[2]
            if f not in cacheL2: cacheL2[f]=Li(2,arg(f),p)
            v=cacheL2[f]*(q if key[1]=='q' else L1[key[1]])
        elif key[0]=='L1^3':
            v=GV(np.ones_like(X.re),np.zeros_like(X.re),p)
            for g in key[1]: v=v*(q if g=='q' else L1[g])
        tot=tot-v*mon(j)*cv
    for j,(cb,cq) in const.items():
        tot=tot-mon(j)*((ratc(cb,p)*Bv+ratc(cq,p)*q**3)%p)
    return int(np.sum(~tot.iszero())), len(X.re)
for which in TG:
    for mode in ('frob','id'):
        print(which,mode,check(which,43,mode),flush=True)
