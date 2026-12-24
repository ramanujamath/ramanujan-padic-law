"""Local matching sections at p=3 for the (17,6,72) cycle z=-1/39168 (F=Q(sqrt17), E=F(sqrt-6)), adapted from
scripts/a2_kappa_local_p3.py (prop:kappa3): tau'_z has form [6,-12,23] (D'=-408), u_+ = sqrt(-6)/6 (form [6,0,1]),
sqrt17 acts as J/24 on L (x) Z_3, phases reduced 3-adically.  CS scales the target constant 8/3 of BLY (3.52)
(CS=1: D = disc F = 17; CS=1/3: the reading D = |D' D_u|).  Run: python3 kappa_p3.py; CS=1/3 python3 kappa_p3.py"""
from fractions import Fraction as Fr
import itertools, cmath
# ---------- F_9 = F_3[r], r^2 = 5 = 2 ----------
P=3
def f9(a,b): return (a%3,b%3)
def fadd(x,y): return f9(x[0]+y[0],x[1]+y[1])
def fsub(x,y): return f9(x[0]-y[0],x[1]-y[1])
def fmul(x,y): return f9(x[0]*y[0]+2*x[1]*y[1], x[0]*y[1]+x[1]*y[0])
def fconj(x): return f9(x[0],-x[1])
def fpow(x,n):
    r=(1,0)
    for _ in range(n): r=fmul(r,x)
    return r
F9=[f9(a,b) for a in range(3) for b in range(3)]
F9x=[x for x in F9 if x!=(0,0)]
def finv(x): return [y for y in F9x if fmul(x,y)==(1,0)][0]
def issq(x): return fpow(x,4)==(1,0)
mu4=[x for x in F9x if fpow(x,4)==(1,0)]
# ---------- target side: L'/L at 3 ----------
# L_3={(x y;3u v)}, L'={(x,y/3;u,v)}; L'/L basis: e1=(0,1/3;0,0), e2=(0,0;1,0). element (s,t)-> (0,s/3; t,0)
import numpy as np
def det(m): return m[0][0]*m[1][1]-m[0][1]*m[1][0]
def mm(a,b): return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def madd(a,b): return [[a[i][j]+b[i][j] for j in range(2)] for i in range(2)]
def msc(c,a): return [[c*a[i][j] for j in range(2)] for i in range(2)]
def B(z,w): return det(madd(z,w))-det(z)-det(w)
import os
SER="-408"
S1={'-408':((-12,46,-12,12),17,8)}
(_a,_b,_c,_d),MM,KK=S1[SER]
s1=[[Fr(_a),Fr(_b)],[Fr(_c),Fr(_d)]]
DZ=int(SER)
s2=[[Fr(0),Fr(2)],[Fr(-12),Fr(0)]]    # u_+ = sqrt(-6)/6, disc -24
assert mm(s1,s1)==[[DZ,0],[0,DZ]] and mm(s2,s2)==[[-24,0],[0,-24]]
def J(z): return mm(mm(s1,z),s2)
def rep(s,t): return [[Fr(0),Fr(s,3)],[Fr(t),Fr(0)]]
def reduce(z):
    # z in L' ; return (s,t) class mod L_3 (3-adically; denominators prime to 3 are units)
    def v3(q):
        q=Fr(q); 
        if q==0: return 99
        n,d=q.numerator,q.denominator; v=0
        while n%3==0: n//=3; v+=1
        while d%3==0: d//=3; v-=1
        return v
    x,y,u,v=z[0][0],z[0][1],z[1][0],z[1][1]
    assert v3(x)>=0 and v3(v)>=0 and v3(u)>=0 and v3(y)>=-1, z
    # s = 3y mod 3, t = u mod 3, as 3-adic residues
    def res(q):
        q=Fr(q); return (q.numerator*pow(q.denominator,-1,3))%3
    return (res(3*y), res(u))
for s,t in itertools.product(range(3),repeat=2):
    z=rep(s,t); Jz=msc(Fr(1,3*KK),J(z)); reduce(Jz)   # J/3 preserves L'
# sqrt5 acts as J/3 on L'/L (F_9-structure)
def sq5(st): return reduce(msc(Fr(1,3*KK),J(rep(*st))))
def amul(a,st):  # a in F_9 acting on L'/L
    s,t=st; r=sq5(st)
    return ((a[0]*s+a[1]*r[0])%3,(a[0]*t+a[1]*r[1])%3)
def Q(z): return det(z)
def trQa(beta,st):
    # tr(beta Q_alpha(z)) = b0 Q(z) + b1 B(Jz,z)/6  (beta=b0+b1 sqrt5), mod Z
    z=rep(*st); return beta[0]*Q(z)+beta[1]*B(J(z),z)/(6*KK)
def v3g(q):
    q=Fr(q)
    if q==0: return 99
    n,d=q.numerator,q.denominator; v=0
    while n%3==0: n//=3; v+=1
    while d%3==0: d//=3; v-=1
    return v
def frac3(q):
    q=Fr(q)
    if v3g(q)>=0: return Fr(0)
    k=-v3g(q); n=q.numerator; d=q.denominator; dd=d//3**k
    return Fr((n*pow(dd,-1,3**k))%(3**k),3**k)
def e(q): return cmath.exp(2j*cmath.pi*float(frac3(q)))
LL=list(itertools.product(range(3),repeat=2))
# well-definedness checks: phases mod 1 well defined on classes
for st in LL:
    z=rep(*st)
    for d in [ [[1,0],[0,0]],[[0,1],[0,0]],[[0,0],[3,0]],[[0,0],[0,1]] ]:
        z2=madd(z,[[Fr(x) for x in r] for r in d])
        for beta in [(1,0),(0,1)]:
            a=beta[0]*Q(z)+beta[1]*B(J(z),z)/(6*KK); b=beta[0]*Q(z2)+beta[1]*B(J(z2),z2)/(6*KK)
            assert v3g(a-b)>=0, (st,d,beta,a,b)
const=Fr(8,3)
CONSTSCALE=Fr(os.environ.get('CS','1'))
for st in LL:
    assert sq5(sq5(st))==((2*st[0])%3,(2*st[1])%3)
print('sqrt17 squares to 17=2 on (L\'/L)_3: ok')
def target(mu):
    # values at coset reps: k=1 and k=w n(beta)
    vals={'1': const*(1 if mu==(0,0) else 0)}
    for beta in F9:
        vals[('w',beta)]=complex(const)*Fr(1,3)*e(trQa(beta,mu))
    return vals
if False:
    print("sqrt5 on L'/L:",{st:sq5(st) for st in LL})
    print("Q(alpha) traces for beta=sqrt5:",{st:trQa((0,1),st)%1 for st in LL})
import sympy as sp
# V0 mod 3: (a,b,nu), a,b in F_3 (as F_9 elements with zero r-part), nu in F_9
def act0(g,v):
    A_,B_,C_,D_=g; a,b,nu=v
    L=[[(a,0),nu],[fconj(nu),(b,0)]]
    G=[[A_,B_],[C_,D_]]; Gct=[[fconj(A_),fconj(C_)],[fconj(B_),fconj(D_)]]
    def mul(X,Y): return [[fadd(fmul(X[i][0],Y[0][j]),fmul(X[i][1],Y[1][j])) for j in range(2)] for i in range(2)]
    R=mul(mul(G,L),Gct)
    assert R[0][0][1]==0 and R[1][1][1]==0 and fconj(R[0][1])==R[1][0]
    return (R[0][0][0],R[1][1][0],R[0][1])
def ginv(g): A_,B_,C_,D_=g; return (D_,f9(-B_[0],-B_[1]),f9(-C_[0],-C_[1]),A_)
def gmul(g,h):
    a,b,c,d=g; e_,f,gg,hh=h
    return (fadd(fmul(a,e_),fmul(b,gg)),fadd(fmul(a,f),fmul(b,hh)),fadd(fmul(c,e_),fmul(d,gg)),fadd(fmul(c,f),fmul(d,hh)))
one=(1,0); zero=(0,0)
I=(one,zero,zero,one); W=(zero,one,f9(-1,0),zero)
def n(beta): return (one,beta,zero,one)
def m(a): return (a,zero,zero,finv(a))
reps=[('1',I)]+[(('w',beta),gmul(W,n(beta))) for beta in F9]
g9=[x for x in F9x if x not in mu4][0]   # coset rep with N=-1
def phi1rho(lam,c):
    for h in mu4:
        if fmul(h,c)==lam:
            x=fpow(h,2); return Fr(1,4)*(1 if x==(1,0) else -1)
    return Fr(0)
V0=[(a,b,nu) for a in range(3) for b in range(3) for nu in F9]
def Fval(v0,c,g):
    # F_{delta_{v0} (x) char(c+3O)}(g) = (1/27) [b(g v0)=0] phi1rho(nu(g v0))
    w=act0(g,v0)
    if w[1]!=0: return Fr(0)
    return Fr(1,27)*phi1rho(w[2],c)
cands=[(v0,c) for v0 in V0 for c in (one,g9)]
A=sp.Matrix([[Fval(v0,c,g) for (v0,c) in cands] for (_,g) in reps])
print("rank of image on 10 coset reps:",A.rank())
# equivariance checks: F(m(a) k) = chi(a) F(k), F(n(b)k)=F(k), right K(3) trivially
import random
def chi(a): return 1 if issq(a) else -1
bad=0
for (v0,c) in random.sample(cands,40):
    for (_,g) in reps:
        for a in F9x:
            if Fval(v0,c,gmul(m(a),g))!=chi(a)*Fval(v0,c,g): bad+=1
        for b in F9:
            if Fval(v0,c,gmul(n(b),g))!=Fval(v0,c,g): bad+=1
print("equivariance failures:",bad)
from sympy.matrices.normalforms import hermite_normal_form
Ap=(A*108).applyfunc(lambda x: sp.Integer(x))
assert all(x.is_integer for x in Ap)
H=hermite_normal_form(Ap)   # columns span the same lattice
H=H[:, [j for j in range(H.shape[1]) if any(H[i,j]!=0 for i in range(H.shape[0]))]]
print("lattice basis shape",H.shape, "index det", abs(H.det()) if H.shape[0]==H.shape[1] else None)
def uv(q):
    q=frac3(q)
    return {Fr(0):(1,0),Fr(1,3):(0,1),Fr(2,3):(-1,-1)}[q]
results={}
for mu in LL:
    t_u=[];t_v=[]
    for (lab,g) in reps:
        if lab=='1':
            t_u.append(Fr(8,3)*CONSTSCALE if mu==(0,0) else Fr(0)); t_v.append(Fr(0))
        else:
            a,b=uv(trQa(lab[1],mu)); t_u.append(Fr(8,9)*a*CONSTSCALE); t_v.append(Fr(8,9)*b*CONSTSCALE)
    dens=[]
    for t in (t_u,t_v):
        tv=sp.Matrix([sp.Rational(x.numerator,x.denominator) for x in t])*108
        y=H.LUsolve(tv)
        d=sp.ilcm(*[sp.fraction(sp.nsimplify(x))[1] for x in y]) if any(y) else 1
        dens.append(d)
    results[mu]=dens
    print(mu, "denominators of integral-lattice solution (u-part, zeta-part):",dens)
assert all(d==[1,1] for d in results.values())
print('p=3, z=-1/39168, constant %s x 8/3: all nine targets are Z[zeta_3]-combinations of the level-3 test functions' % CONSTSCALE)
