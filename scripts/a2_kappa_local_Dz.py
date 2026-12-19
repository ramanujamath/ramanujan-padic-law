"""
Brute-force check of the local matching integral of Bruinier-Li-Yang (our reading of (3.38)):
  F(g) = int_{H1(Q_p)} rho(h) int_{V^+} phi((g,h)^{-1} v) dv dh,   v=(x,0,lam,lam),
with V = {(a,b,nu,mu): a,b in Q_p, nu,mu in F_p}, Q = ab - N(nu) + N(mu),
G0=SL2(F_p) acting on Lambda=[[a,nu],[nu',b]] by gamma Lambda gamma'^t, H1=F^1 acting on mu.
phi = char of  V_p = {a,b in Z_p, nu,mu in d^{-1}, nu-mu in O_F}.
We work with F=Q(sqrt m), elements x+y*sqrt(m) with x,y rational, exact via Fractions,
and integrate lam over d^{-1}/p^N O by counting residues (exact for these lattices).
"""
from fractions import Fraction as Fr
import itertools, math, random, sys

def vp(x,p):
    x=Fr(x)
    if x==0: return 10**9
    n,d=x.numerator,x.denominator; v=0
    while n%p==0: n//=p; v+=1
    while d%p==0: d//=p; v-=1
    return v

class Fq:
    m=5
    def __init__(s,x,y=0): s.x=Fr(x); s.y=Fr(y)
    def __add__(s,o): o=o if isinstance(o,Fq) else Fq(o); return Fq(s.x+o.x,s.y+o.y)
    __radd__=__add__
    def __sub__(s,o): o=o if isinstance(o,Fq) else Fq(o); return Fq(s.x-o.x,s.y-o.y)
    def __neg__(s): return Fq(-s.x,-s.y)
    def __mul__(s,o):
        o=o if isinstance(o,Fq) else Fq(o); m=Fq.m
        return Fq(s.x*o.x+m*s.y*o.y, s.x*o.y+s.y*o.x)
    __rmul__=__mul__
    def conj(s): return Fq(s.x,-s.y)
    def N(s): return s.x*s.x-Fq.m*s.y*s.y
    def tr(s): return 2*s.x
    def inv(s): n=s.N(); return Fq(s.x/n,-s.y/n)
    def __truediv__(s,o): o=o if isinstance(o,Fq) else Fq(o); return s*o.inv()
    def __repr__(s): return f"({s.x}+{s.y}r)"

def in_O(z,p):
    # O_F = Z[(1+sqrt m)/2] if m%4==1 else Z[sqrt m]; p odd here so just Z_p[sqrt m] p-integrality
    # element x+y sqrt m is p-integral iff x,y p-integral (p odd, p | m allowed: then x+y r integral iff x,y integral)
    return vp(z.x,p)>=0 and vp(z.y,p)>=0
def in_dinv(z,p):
    # d^{-1} at p|m (ramified): (1/sqrt m) O  <=> sqrt(m)*z in O
    if Fq.m%p==0: return in_O(z*Fq(0,1),p)
    return in_O(z,p)

def charV(a,b,nu,mu,p):
    return vp(a,p)>=0 and vp(b,p)>=0 and in_dinv(nu,p) and in_dinv(mu,p) and in_O(nu-mu,p)

def act(g,a,b,nu):
    # Lambda -> gamma Lambda gamma'^t ; gamma=[[A,B],[C,D]] entries in Fq
    A,B,C,D=g
    L=[[Fq(a),nu],[nu.conj(),Fq(b)]]
    gc=[[A.conj(),C.conj()],[B.conj(),D.conj()]]  # gamma'^t
    M=[[sum((g_[i][k]*L[k][j] for k in range(2)),Fq(0)) for j in range(2)] for i,g_ in [(0,[[A,B],[C,D]]),(1,[[A,B],[C,D]])]]
    R=[[sum((M[i][k]*gc[k][j] for k in range(2)),Fq(0)) for j in range(2)] for i in range(2)]
    assert R[0][0].y==0 and R[1][1].y==0, R
    assert (R[0][1].conj()-R[1][0]).x==0 and (R[0][1].conj()-R[1][0]).y==0
    return R[0][0].x, R[1][1].x, R[0][1]

def Finv(g):
    A,B,C,D=g; return (D,-B,-C,A)

def F_value(g,p,rho_sign,N=2):
    """F(g) for phi=charV, rho = sign character on F^1 (rho(-K)=rho_sign), ramified p|m.
    H1=F^1 = K u -K, vol(K)=1/2.  Integral over x in Q_p, lam in F_p: count on grid
    x in p^{-N}Z/p^N Z, lam in p^{-N}d^{-1} / p^N O."""
    gi=Finv(g); tot=Fr(0)
    r=Fq(0,1); 
    # lam = (s + t*sqrt m)/sqrt m * p^{-N} ... simpler: lam = u/p^N + w*r/p^N with u,w in range(p^{2N}) covers p^{-N}O; add d^{-1}: lam/ sqrt m
    cnt={1:0,-1:0}
    pts=0
    for u in range(p**(2*N)):
        for w in range(p**(2*N)):
            lam=Fq(Fr(u,p**N),Fr(w,p**N))/r   # ranges over p^{-N} d^{-1} mod p^N d^{-1}
            for xx in range(p**(2*N)):
                x=Fr(xx,p**N)
                a,b,nu=act(gi,x,0,lam)
                for hs in (1,-1):
                    if charV(a,b,nu,lam*hs,p): cnt[hs]+=1
    # cell volume: dx cell = p^{-N}; dlam cell = vol(p^N d^{-1}) = |p^N|_F * vol(d^{-1}) = p^{-2N} * p^{1/2}
    # return coefficient of sqrt(p): F = (1/2)(cnt[1]-... )*p^{-N}*p^{-2N}*sqrt(p)
    val=Fr(1,2)*(cnt[1]+rho_sign*cnt[-1])*Fr(1,p**N)*Fr(1,p**(2*N))
    return val  # times sqrt(p)

if False:
    for (m,p,rs) in [(5,5,-1),(14,7,1),(11,11,-1)]:
        if p>7: N=1
        else: N=1
        Fq.m=m
        I=(Fq(1),Fq(0),Fq(0),Fq(1))
        v=F_value(I,p,rs,N)
        L=Fr(1)/(1-Fr(rs,p))      # L(1,chi_v), q_v=p
        target_over_sqrtp = (1-Fr(1,p*p))*L   # |D/D_E|_p^{1/2} = sqrt(p)
        print(f"m={m} p={p} rho(-1)={rs}: F(1)/sqrt(p) = {v}, predicted (p{'+' if rs==1 else '-'}1)/(2p) = {Fr(p+rs,2*p)}; target/sqrt(p) = {target_over_sqrtp}; ratio r = {target_over_sqrtp/v}")

# ---- checks reported in prop:kappaDz (run: python3 scripts/a2_kappa_local_Dz.py) ----
def run_checks():
    out=[]
    for (m,p,rs) in [(5,5,-1),(14,7,1)]:
        Fq.m=m
        I=(Fq(1),Fq(0),Fq(0),Fq(1))
        v=F_value(I,p,rs,1)
        tgt=(1-Fr(1,p*p))/(1-Fr(rs,p))
        out.append((m,p,rs,v,tgt,tgt/v))
        print(f"F=Q(sqrt{m}), p={p}, rho(-1)={rs}: F(1)/sqrt p={v}  target/sqrt p={tgt}  ratio={tgt/v}")
        assert tgt/v==2
    Fq.m=5; p=5; r=Fq(0,1)
    I=(Fq(1),Fq(0),Fq(0),Fq(1)); base=F_value(I,p,-1,1)
    A,B,C=Fq(3,1),Fq(1,2),Fq(1,-1); D=(Fq(1)+B*C)/A
    for name,g in [("n(1+sqrt5)",(Fq(1),Fq(1,1),Fq(0),Fq(1))),("nbar(2-sqrt5)",(Fq(1),Fq(0),Fq(2,-1),Fq(1))),
                   ("w",(Fq(0),Fq(1),Fq(-1),Fq(0))),("m(2+sqrt5)",(Fq(2,1),Fq(0),Fq(0),Fq(2,1).inv())),("k",(A,B,C,D))]:
        val=F_value(g,p,-1,1); print(name,val); assert val==base
    print("all checks passed")
if __name__=="__main__": run_checks()
