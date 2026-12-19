"""prop:L1vAZ(1): class constants P_{j,b,c}(v) of the p-not-dividing-k terms and the finite identity Sigma_m(v) = 4 gamma(m-1+v) r_{m-1}(v), m<=7."""
from fractions import Fraction as Fr
import os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'germs.py')).read().split('def gser')[0])
a,b,c,d=14,6,192,-12
def B(Q,eps):
    # finite-product Gamma(Q+1+eps v)/Gamma(1+eps v) as Laurent series in v, returned as (order, [c0,c1,c2,c3...]) mod v^3 relative
    # represent as dict power->coef up to needed precision
    eps=Fr(eps)
    poly={0:Fr(1)}
    def mulp(P,R):
        out={}
        for i,x in P.items():
            for j,y in R.items():
                if i+j<=4: out[i+j]=out.get(i+j,0)+x*y
        return out
    if Q>=0:
        for t in range(1,Q+1): poly=mulp(poly,{0:Fr(t),1:eps})
        return poly
    # 1/prod_{t=0}^{-Q-1} (-t+eps v)
    if eps==0: raise ZeroDivisionError
    den={0:Fr(1)}
    # factor t=0: eps v -> handle as v^{-1}/eps
    inv={-1:1/eps}
    for t in range(1,-Q):
        # 1/(-t+eps v) = -1/t * 1/(1 - eps v/t) = -1/t sum (eps v/t)^i
        inv=mulp(inv,{i:-Fr(1,t)*(eps/t)**i for i in range(0,5)})
    return inv
def mulp(P,R):
    out={}
    for i,x in P.items():
        for j,y in R.items():
            if -4<=i+j<=4: out[i+j]=out.get(i+j,0)+x*y
    return out
def invp(P):
    # inverse of Laurent poly with lowest term
    lo=min(k for k,v in P.items() if v!=0); c0=P[lo]
    # P = c0 v^lo (1 + R)
    R={k-lo:v/c0 for k,v in P.items() if k!=lo}
    S={0:Fr(1)}; term={0:Fr(1)}
    for _ in range(5):
        term=mulp(term,{k:-v for k,v in R.items()})
        S={k:S.get(k,0)+term.get(k,0) for k in set(S)|set(term)}
    return {k-lo:v/c0 for k,v in S.items()}
def classP(m,j,b2,c3,lam):
    Q1=2*j+b2; Q2=2*m-2*j-1-b2; Q3=2*m-3*j-c3; Q4=j; Q5=m-j-1; Q6=m-3*j-c3
    eps=[2*lam,2-2*lam,2-3*lam,lam,1-lam,1-3*lam]
    if Q6<0 and eps[5]==0: return None   # exact zero
    num=mulp(mulp(B(Q1,eps[0]),B(Q2,eps[1])),B(Q3,eps[2]))
    den=mulp(mulp(mulp(mulp(B(Q4,eps[3]),B(Q4,eps[3])),B(Q4,eps[3])),mulp(mulp(B(Q5,eps[4]),B(Q5,eps[4])),B(Q5,eps[4]))),B(Q6,eps[5]))
    P=mulp(num,invp(den))
    assert all(v==0 for k,v in P.items() if k<0), P
    return [P.get(i,Fr(0)) for i in range(3)]
SIG={(0,1):1,(0,2):-1,(1,2):-1,(1,3):1}
r=deform(a,b,c,d,8,1)
allok=True
for m in range(1,8):
    tot=[Fr(0)]*3
    for which,lam,wt,kmaxrule in (('T',Fr(1,3),Fr(3,2),'third'),('S',Fr(0),Fr(-1,3),'all')):
        for j in range(m):
            for (b2,c3),sg in SIG.items():
                if which=='T' and c3>m-3*j: continue
                P=classP(m,j,b2,c3,lam)
                if P is None: continue
                coef=wt*4*(-1)**(j+b2)*sg
                tot=[x+coef*y for x,y in zip(tot,P)]
    y=[Fr(m-1),Fr(1),Fr(0)]; gam=vmul([y[0]+1,Fr(1),Fr(0)],[4*y[0]+3,Fr(4),Fr(0)]); gam=[x/3 for x in gam]
    target=[4*x for x in vmul(gam,r[m-1])]
    print(m,tot==target,tot,target)
    allok&=(tot==target)
print('finite identities m<=7:',allok)
# compare with numerics for m=1: T class (0,0,1)
print('m=1 T(0,0,1) const:', [Fr(3,2)*4*x for x in classP(1,0,0,1,Fr(1,3))])
