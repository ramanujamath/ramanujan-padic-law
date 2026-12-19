# Local matching at p=2 for the five quadratic series. Exact arithmetic in Q(sqrt m).
from fractions import Fraction as Fr
import itertools, os, sys
SER=os.environ.get('SER','-15')
S1={'-15':((3,2,-12,-3),5,1),'-168':((0,14,-12,0),14,2),'-312':((0,26,-12,0),26,2),'-132':((6,14,-12,-6),11,2),'-708':((6,62,-12,-6),59,2)}
(_a,_b,_c,_d),M,KK=S1[SER]; DZ=int(SER)
E_LEV=int(os.environ.get('ELEV','2'))
def v2(q):
    q=Fr(q)
    if q==0: return 99
    n,d=q.numerator,q.denominator; v=0
    while n%2==0: n//=2; v+=1
    while d%2==0: d//=2; v-=1
    return v
class K:
    def __init__(s,x,y=0): s.x=Fr(x); s.y=Fr(y)
    def __add__(s,o): o=o if isinstance(o,K) else K(o); return K(s.x+o.x,s.y+o.y)
    __radd__=__add__
    def __sub__(s,o): o=o if isinstance(o,K) else K(o); return K(s.x-o.x,s.y-o.y)
    def __rsub__(s,o): return K(o)-s
    def __neg__(s): return K(-s.x,-s.y)
    def __mul__(s,o): o=o if isinstance(o,K) else K(o); return K(s.x*o.x+M*s.y*o.y,s.x*o.y+s.y*o.x)
    __rmul__=__mul__
    def conj(s): return K(s.x,-s.y)
    def N(s): return s.x*s.x-M*s.y*s.y
    def inv(s): n=s.N(); return K(s.x/n,-s.y/n)
    def __eq__(s,o): o=o if isinstance(o,K) else K(o); return s.x==o.x and s.y==o.y
    def __hash__(s): return hash((s.x,s.y))
    def __repr__(s): return f"({s.x}+{s.y}r)"
r=K(0,1)
# Z_2-bases
if M%4==1:
    Ob=(K(1),K(Fr(1,2),Fr(1,2))); Db=Ob
else:
    Ob=(K(1),r); Db=(K(Fr(1,2)),K(0,Fr(1,2*M)))
def coords(z,b):
    # solve z=c0 b0 + c1 b1
    (a0,a1),(b0,b1)=(b[0].x,b[0].y),(b[1].x,b[1].y)
    det=a0*b1-a1*b0
    c0=(z.x*b1-z.y*b0)/det; c1=(a0*z.y-a1*z.x)/det
    return c0,c1
def inlat(z,b,k=0):  # z in 2^k * lattice
    return all(v2(c)>=k for c in coords(z,b))
def res(q,mod):  # 2-adic residue of rational q (2-integral) mod 2^?
    q=Fr(q); assert v2(q)>=0
    return (q.numerator*pow(q.denominator,-1,mod))%mod
def cls(z,b,e):  # class of z in lattice b modulo 2^e lattice
    return tuple(res(c,2**e) for c in coords(z,b))
def fromcls(t,b): return t[0]*b[0]+t[1]*b[1]
volO={5:Fr(1),14:None,26:None,11:Fr(1,2),59:Fr(1,2)}
idxD = 1 if M%4==1 else (8 if M%4==2 else 4)
# ----- target constant / vol(O):  (3/4)|D/D_E|_2^{1/2} L(1,chi_v) / vol(O)
CONST={'-15':Fr(1),'-168':Fr(4),'-312':Fr(4),'-132':Fr(2),'-708':Fr(2)}[SER]
# ----- chi_v and rho on F^1
split = (M%4==1)   # E/F split at 2 for m=5 (Q_4 contains sqrt-3); inert otherwise
if M%4==1: pi=K(2)
elif M%4==2: pi=r
else: pi=K(1,1)
def chi_unit_or_pi(is_pi): return 1 if (split or not is_pi) else -1
# ---------- F^1 mod 2^n ----------
def units_mod(n):
    out=[]
    for c0 in range(2**n):
        for c1 in range(2**n):
            u=c0*Ob[0]+c1*Ob[1]
            if v2(u.N())==0: out.append(u)
    return out
def F1_image(n):
    img={}
    for u in units_mod(n+2):
        h=u*u.conj().inv()
        img.setdefault(cls(h,Ob,n),[h,1])
    if not split:
        p_=pi*pi.conj().inv()
        for u in units_mod(n+2):
            h=p_*u*u.conj().inv()
            key=cls(h,Ob,n)
            if key in img and img[key][1]!=-1: raise Exception("cosets not disjoint mod 2^%d"%n)
            img.setdefault(key,[h,-1])
    return img
NN=E_LEV+1
F1img=F1_image(NN)
volKn=Fr(1,len(F1img))
# ---------- V0 classes ----------
e=E_LEV
def nu_classes(): return [fromcls((i,j),Db) for i in range(2**e) for j in range(2**e)]
NU=nu_classes()
V0=[(a,b,nu) for a in range(2**e) for b in range(2**e) for nu in NU]
def act0(g,v):
    A_,B_,C_,D_=g; a,b,nu=v
    L=[[K(a),nu],[nu.conj(),K(b)]]
    G=[[A_,B_],[C_,D_]]; Gc=[[A_.conj(),C_.conj()],[B_.conj(),D_.conj()]]
    def mul(X,Y): return [[X[i][0]*Y[0][j]+X[i][1]*Y[1][j] for j in range(2)] for i in range(2)]
    R=mul(mul(G,L),Gc)
    assert R[0][0].y==0 and R[1][1].y==0
    return (R[0][0].x,R[1][1].x,R[0][1])
def nucls(nu): return cls(nu,Db,e)
CC=[fromcls((i,j),Db) for i in range(2**NN) for j in range(2**NN)]   # c in d^{-1}/2^NN d^{-1}
volphi1=Fr(idxD, 4**NN)
def I_e(nu0,c):
    s=0
    t=nucls(nu0)
    for key,(h,rh) in F1img.items():
        if cls(h*c,Db,e)==t: s+=rh
    return volKn*volphi1*s
# ---------- coset reps of B\K / K(2^e): primitive bottom rows mod units ----------
def elems_mod(n): return [fromcls((i,j),Ob) for i in range(2**n) for j in range(2**n)]
Oe=elems_mod(e)
unitsE=[u for u in Oe if v2(u.N())==0]
def isunit(z): return v2(z.N())==0
reps=[]; seen=set()
for c in Oe:
    for d in Oe:
        if not (isunit(c) or isunit(d)): continue
        key=min(tuple(cls(u*c,Ob,e)+cls(u*d,Ob,e)) for u in unitsE)
        if key in seen: continue
        seen.add(key)
        if isunit(d): k=(d.inv(),K(0),c,d)
        else: k=(K(0),-c.inv(),c,d)
        reps.append(k)
def F_lhs(v0,c,k):
    a,b,nu=act0(k,v0)
    if v2(b)<e: return Fr(0)
    return Fr(1,2**e)*I_e(nu,c)
