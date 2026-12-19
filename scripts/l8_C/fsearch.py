import sys; sys.path.insert(0,'.')
import numpy as np, sympy as sp, flint, itertools, time
from sunits import sunit_args, x
def ratfun(f):
    num,den=sp.fraction(sp.together(f))
    return sp.Poly(num,x).all_coeffs(), sp.Poly(den,x).all_coeffs()
def evalrat(f,xs,p):
    nc,dc=ratfun(f)
    def horner(cs):
        r=np.zeros_like(xs)
        for c in cs:
            c=sp.Rational(c); cv=c.p*pow(c.q,-1,p)%p
            r=(r*xs+cv)%p
        return r
    n=horner(nc); d=horner(dc)
    if np.any(d==0): return None
    dinv=np.array([pow(int(v),-1,p) for v in d],dtype=np.int64)
    return n*dinv%p
def Li(s,a,p):
    acc=np.zeros_like(a); pw=np.ones_like(a)
    for k in range(1,p):
        pw=pw*a%p; acc=(acc+pw*pow(k,-s,p))%p
    return acc
def Zv(a,b,p):
    S=np.zeros_like(a); tot=np.zeros_like(a); pa=np.ones_like(a); pb=np.ones_like(a)
    for k in range(1,p):
        pa=pa*a%p; tot=(tot+pa*(pow(k,-2,p))%p*S)%p
        pb=pb*b%p; S=(S+pb*pow(k,-1,p))%p
    return tot
def run(p, ycol, targets, A, nmon=4, extra_gens=()):
    xs=np.array([v for v in range(2,p-1)],dtype=np.int64)
    # drop points where any arg undefined
    vals={}
    good=np.ones(len(xs),bool)
    for f in A:
        nc,dc=ratfun(f)
    argv={}
    for f in A:
        num,den=sp.fraction(sp.together(f))
        dv=evalrat(den,xs,p)
        good&=(dv!=0)
    xs=xs[good]
    for f in A: argv[f]=evalrat(f,xs,p)
    yv=np.full_like(xs,ycol%p)
    q=(pow(2,p-1,p*p)-1)//p%p
    cols={}
    for f in A:
        cols[('L3',f)]=Li(3,argv[f],p)
    L2={f:Li(2,argv[f],p) for f in A}
    L1g={'x':Li(1,xs,p),'1+x':Li(1,(1+xs)%p,p),'q':np.full_like(xs,q)}
    for g in extra_gens: L1g[str(g)]=Li(1,evalrat(g,xs,p),p)
    for g,v in L1g.items():
        for f in A: cols[('L1L2',g,f)]=v*L2[f]%p
    for trip in itertools.combinations_with_replacement(list(L1g),3):
        v=np.ones_like(xs)
        for g in trip: v=v*L1g[g]%p
        cols[('L1^3',trip)]=v
    Bv=0
    inv=[0]+[pow(k,-1,p) for k in range(1,p)]
    # B = zeta(2,1;1,1)
    H=0
    for k in range(1,p): Bv=(Bv+inv[k]*inv[k]*H)%p; H=(H+inv[k])%p
    cols[('B',)]=np.full_like(xs,Bv)
    names=[]; M=[]
    for k,v in cols.items():
        m=np.ones_like(xs)
        for j in range(nmon):
            names.append((j,k)); M.append(v*m%p); m=m*xs%p
    M=np.array(M).T
    res={}
    for tn,(a,b) in targets.items():
        av=evalrat(a,xs,p); bv=evalrat(b,xs,p) if not isinstance(b,int) else np.full_like(xs,b%p)
        t=Zv(av,bv,p)
        tt=[]; m=np.ones_like(xs)
        for j in range(nmon): tt.append(t*m%p); m=m*xs%p
        r0=flint.nmod_mat(M.tolist(),p).rank()
        r1=flint.nmod_mat(np.column_stack([M,t]).tolist(),p).rank()
        res[tn]=(M.shape,r0,r1)
    return res
if __name__=='__main__':
    gens=[x,1-x,1+x,sp.Integer(2)]
    A=sorted([a for a in sunit_args(gens) if not a.is_number],key=str)
    t0=time.time()
    tg={'Z(x,-1)':(x,-1),'Z(-1,x)':(sp.Integer(-1),x),'Z(x,1)':(x,1),'Z(1,x)':(sp.Integer(1),x),'Z(x,x)':(x,x),'Z(-x,-1)':(-x,-1)}
    for p in [1009]:
        print(p, run(p,-1,tg,A), time.time()-t0, flush=True)
