from ps import *
from math import comb, factorial
from sympy import bernoulli
import sympy as sp
a9,b9,c9,lam=9,3,27,3
def Gam(n,s0):
    P=one()
    for t in range(1,n+1): P=mul(P,lin(t,s0))
    return P
def g3(k,s0):
    if k%3: return z()
    s=k//3; A=Gam(k,s0); C=Gam(s,Fr(s0,3))
    return sc((-1)**s,mul(A,inv(mul(mul(C,C),C))))
def T(n,s0):
    S=z()
    for k in range(0,n+1,3):
        bb=sc(Fr(3**(n-k),factorial(n-k)),mul(Gam(n,s0),inv(Gam(k,s0))))
        S=add(S,mul(bb,g3(k,s0)))
    return S
P_,J_,X_,v_,N_=sp.symbols('P J X v N')
def predicted(p):
    B=sp.Rational(str(bernoulli(p-3))); Q=sp.Rational(3**(p-1)-1,p)
    rs=sp.Integer(1)
    def trP(e,d=4):
        e=sp.expand(e); return sum(e.coeff(P_,i)*P_**i for i in range(d))
    for r in range(1,p):
        lead=sp.Integer(1); unit=sp.Rational((-1)**r,27**r); L=0; npw=0
        for s in range(3*r):
            if s%p==0: lead*=P_*(X_-s//p); npw+=1
            else:
                unit*=-s; L+=sum(-(X_*P_)**k/(k*sp.Integer(s)**k) for k in range(1,4))
        for t in range(1,r+1):
            unit/=sp.Integer(t)**3; L+=-3*sum((-1)**(k+1)*(J_*P_)**k/(k*sp.Integer(t)**k) for k in range(1,4))
        d=4-npw
        if d<=0: continue
        L=trP(L,d); ex=trP(sum(L**i/sp.factorial(i) for i in range(d)),d)
        rs+=trP(lead*unit*ex)
    phi=lambda y:y**3-y
    jac=1-P_**3*B/3*((phi(3*J_+X_)-phi(v_))/3-phi(X_)/3-(phi(J_)-phi(v_/3)))
    qp=sum(sp.expand_func(sp.binomial(X_,i))*(P_*Q)**i for i in range(4))
    e=sp.expand(rs*jac*qp); e=sum(e.coeff(P_,i)*P_**i for i in range(4))
    return sp.expand(e.subs(P_,p))
def Pb(p):
    e=sp.expand(predicted(p).subs(J_,(N_-X_)/3)); out={}; rem=e
    for bb in range(3,-1,-1):
        cb=sp.Poly(rem,X_).coeff_monomial(X_**bb) if bb>0 else rem
        out[bb]=sp.expand(cb); rem=sp.expand(rem-cb*sp.expand_func(sp.ff(X_,bb)))
    return out
def tolist(expr):
    f=sp.Poly(sp.expand(expr),v_)
    return [Fr(int(sp.numer(f.coeff_monomial(v_**i))),int(sp.denom(f.coeff_monomial(v_**i)))) for i in range(K)]
def residual(p,seqfun,pb):
    res={}
    for m in range(1,p):
        ex=seqfun(m*p,p); tot=z()
        for bb,cb in pb.items():
            if m<bb: continue
            cl=tolist((cb*sp.expand_func(sp.ff(N_,bb))*lam**bb).subs(N_,m+v_))
            tot=add(tot,mul(cl,seqfun(m-bb,1)))
        res[m]=sub(ex,tot)
    return res
if __name__=='__main__':
    import time
    for p in (11,13):
        t0=time.time(); pb=Pb(p)
        print(p,'T',min(vpP(r,p) for r in residual(p,T,pb).values()),time.time()-t0,flush=True)
        rp=rhoseq(a9,b9,c9,(p-1)*p,p); r1=rhoseq(a9,b9,c9,p,1)
        sf=lambda n,s: rp[n] if s==p else r1[n]
        res=residual(p,sf,pb)
        print(p,'rho',[[vp(x,p) for x in res[m]] for m in range(1,p)],flush=True)
