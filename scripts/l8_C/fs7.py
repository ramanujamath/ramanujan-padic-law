import sys; sys.path.insert(0,'.')
from fs3 import *
import pickle
def derive(A,tg,nmon=2,primes=(1009,1013,1019,1021,1031,1033,1039,1049)):
    sols={}; consts={}
    for p in primes:
        xs,names,M=columns(p,A,nmon)
        av=evalrat(sp.sympify(tg[0]),xs,p); bv=evalrat(sp.sympify(tg[1]),xs,p); t=Zv(av,bv,p)
        # drop B columns (constants fitted separately); add constant monomial columns 1,x,.. explicitly
        keep=[k for k,n in enumerate(names) if n[1]!=('B',)]
        Mk=M[:,keep]; nk=[names[k] for k in keep]
        mons=np.array([[pow(int(v),j,p) for j in range(nmon)] for v in xs],dtype=np.int64)
        Mf=np.column_stack([mons,Mk]); nf=[('mon',j) for j in range(nmon)]+nk
        s=solve_canon(Mf,t,p); sols[p]=s
        inv=[0]+[pow(k,-1,p) for k in range(1,p)]; Bv=0; H=0
        for k in range(1,p): Bv=(Bv+inv[k]*inv[k]*H)%p; H=(H+inv[k])%p
        q=(pow(2,p-1,p*p)-1)//p%p
        consts[p]=(Bv,q**3%p)
    out={}
    for j in sorted(set().union(*[set(s) for s in sols.values()])):
        if nf[j][0]=='mon': continue
        v=crt_rr({p:sols[p].get(j,0) for p in sols})
        if v: out[nf[j]]=v
    cst={}
    for j in range(nmon):
        S=2**60; ps=list(primes)
        Bm=[[1,0,0]+[sols[p].get(j,0)*S for p in ps],[0,1,0]+[consts[p][0]*S for p in ps],[0,0,1]+[consts[p][1]*S for p in ps]]
        for k,p in enumerate(ps): Bm.append([0,0,0]+[p*S if kk==k else 0 for kk in range(len(ps))])
        for r in flint.fmpz_mat(Bm).lll().tolist():
            r=list(map(int,r))
            if all(v==0 for v in r[3:]) and r[0]: cst[j]=(Fr(-r[1],r[0]),Fr(-r[2],r[0])); break
    return out,cst
if __name__=='__main__':
    A=[-1/(x - 1), -1/(x**2 - 1), -2/(x - 1), -4*x/(x - 1)**2, -x, 2*x/(x - 1), x, x + 1, x**2/(x**2 - 1), x/(x + 1), x/(x - 1)]
    out,cst=derive(A,(x,-1))
    for k,v in out.items(): print(v,k)
    print('const',cst,'nterms',len(out))
    pickle.dump((A,out,cst),open('formula_min_Zxm1.pkl','wb'))
    A4=[x,1-x,1/x,1/(1-x),x/(x-1),(x-1)/x]
    out,cst=derive(A4,(x,1))
    for k,v in out.items(): print(v,k)
    print('const',cst,'nterms',len(out))
    pickle.dump((A4,out,cst),open('formula_min_Zx1.pkl','wb'))
