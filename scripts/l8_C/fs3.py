import sys; sys.path.insert(0,'.')
from fsearch import *
import pickle
from fractions import Fraction as Fr
def columns(p, A, nmon=4):
    xs=np.array([v for v in range(2,p-1)],dtype=np.int64)
    good=np.ones(len(xs),bool)
    for f in A:
        num,den=sp.fraction(sp.together(f)); good&=(evalrat(den,xs,p)!=0)
    xs=xs[good]
    argv={f:evalrat(f,xs,p) for f in A}
    q=(pow(2,p-1,p*p)-1)//p%p
    cols={}
    for f in A: cols[('L3',f)]=Li(3,argv[f],p)
    L2={f:Li(2,argv[f],p) for f in A}
    L1g={'q':np.full_like(xs,q),'x':Li(1,xs,p),'1+x':Li(1,(1+xs)%p,p)}
    for g,v in L1g.items():
        for f in A: cols[('L1L2',g,f)]=v*L2[f]%p
    for trip in itertools.combinations_with_replacement(list(L1g),3):
        v=np.ones_like(xs)
        for g in trip: v=v*L1g[g]%p
        cols[('L1^3',trip)]=v
    inv=[0]+[pow(k,-1,p) for k in range(1,p)]; Bv=0; H=0
    for k in range(1,p): Bv=(Bv+inv[k]*inv[k]*H)%p; H=(H+inv[k])%p
    cols=dict([(('B',),np.full_like(xs,Bv))]+list(cols.items()))
    names=[]; M=[]
    for j in range(nmon):
        m=xs**0 if j==0 else np.array([pow(int(v),j,p) for v in xs],dtype=np.int64)
        for k,v in cols.items(): names.append((j,k)); M.append(v*m%p)
    return xs,names,np.array(M).T
def solve_canon(M,t,p):
    A=flint.nmod_mat(np.column_stack([M,t]).tolist(),p)
    R,rk=A.rref(); n=M.shape[1]
    sol={}
    for r in range(rk):
        row=[int(R[r,c]) for c in range(n+1)]
        j=next(c for c in range(n+1) if row[c])
        if j==n: return None
        sol[j]=row[n]
    return sol
def crt_rr(resid):
    # resid: {p:value}; return Fraction via rational reconstruction
    from sympy.ntheory.modular import crt
    ps=list(resid); N=1
    for p in ps: N*=p
    v=int(crt(ps,[resid[p] for p in ps])[0])
    # rational reconstruction
    r0,r1=N,v; s0,s1=0,1
    import math
    bound=math.isqrt(N//2)
    while r1>bound:
        qq=r0//r1; r0,r1=r1,r0-qq*r1; s0,s1=s1,s0-qq*s1
    return Fr(r1,s1) if s1 else None
if __name__=='__main__':
    gens=[x,1-x,1+x,sp.Integer(2)]
    A=sorted([a for a in sunit_args(gens) if not a.is_number],key=str)
    which=sys.argv[1] if len(sys.argv)>1 else 'Z(x,-1)'
    tgt={'Z(x,-1)':(x,-1),'Z(x,1)':(x,1),'Z(-1,x)':(sp.Integer(-1),x),'Z(1,x)':(sp.Integer(1),x)}[which]
    sols={}
    for p in [1009,1013,1019,1021,1031,1033]:
        xs,names,M=columns(p,A)
        a,b=tgt
        av=evalrat(sp.sympify(a),xs,p); bv=evalrat(sp.sympify(b),xs,p)
        t=Zv(av,bv,p)
        sols[p]=solve_canon(M,t,p); print(p,len(sols[p]),flush=True)
    keys=set().union(*[set(s) for s in sols.values()])
    out={}
    for j in sorted(keys):
        out[names[j]]=crt_rr({p:sols[p].get(j,0) for p in sols})
    for k,v in out.items(): print(k,v)
    pickle.dump((A,out),open(f'formula_{which}.pkl','wb'))
