from p2base import *
import p2base as _P
_a,_b,_c,_d=_P._a,_P._b,_P._c,_P._d
import numpy as np, sympy as sp
# ----- W=M2(Q_2) as Q^4 via (x,y,u,v) -----
def tom(c): return [[Fr(c[0]),Fr(c[1])],[Fr(c[2]),Fr(c[3])]]
def tov(z): return [z[0][0],z[0][1],z[1][0],z[1][1]]
def det2(m): return m[0][0]*m[1][1]-m[0][1]*m[1][0]
def mm(a,b): return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
s1=[[Fr(_a),Fr(_b)],[Fr(_c),Fr(_d)]]; s2=[[Fr(-3),Fr(2)],[Fr(-6),Fr(3)]]
def J(z): return mm(mm(s1,z),s2)
def Bq(a,b):  # bilinear of det on vectors
    za,zb=tom(a),tom(b); zs=[[za[i][j]+zb[i][j] for j in range(2)] for i in range(2)]
    return det2(zs)-det2(za)-det2(zb)
def Qq(a): return det2(tom(a))
def Jv(a): return tov(J(tom(a)))
# sqrt m as operator: sign chosen so that (sqrtm)^2=m
def sqm(a): return [x/(3*KK) for x in Jv(a)]
def omega1(a):
    if M%4==1: return [ (a[i]+sqm(a)[i])/2 for i in range(4)]
    return sqm(a)
def Oact_vec(beta,a):  # beta in K (field elt) acting: beta.x + beta.y sqrt m
    sa=sqm(a); return [beta.x*a[i]+beta.y*sa[i] for i in range(4)]
# lattices as basis matrices (columns), sympy Rational
def Mat(cols): return sp.Matrix([[sp.Rational(c[i].numerator,c[i].denominator) for c in cols] for i in range(4)])
BL=[[1,0,0,0],[0,1,0,0],[0,0,2,0],[0,0,0,1]]
BL=[[Fr(x) for x in c] for c in BL]
def coordsL(Bm,a):
    v=Bm.LUsolve(sp.Matrix([sp.Rational(x.numerator,x.denominator) for x in a]))
    return [Fr(int(sp.fraction(t)[0]),int(sp.fraction(t)[1])) for t in v]
def inL(Bm,a): return all(v2(c)>=0 for c in coordsL(Bm,a))
BmL=Mat(BL)
# L^- = {z in L: omega1 z in L}: search c mod 4 in L-coords
cand=[]
for c in itertools.product(range(4),repeat=4):
    z=[sum(Fr(c[j])*BL[j][i] for j in range(4)) for i in range(4)]
    if inL(BmL,omega1(z)): cand.append(z)
gens=cand+[[4*x for x in b] for b in BL]
G=sp.Matrix([[sp.Rational(g[i].numerator,g[i].denominator) for g in gens] for i in range(4)])
# HNF over Z (all entries integers here)
from sympy.matrices.normalforms import hermite_normal_form
H=hermite_normal_form(G)
H=H[:, [j for j in range(H.shape[1]) if any(H[i,j]!=0 for i in range(4))]]
Lm=[[Fr(int(H[i,j])) for i in range(4)] for j in range(H.shape[1])]
BmLm=Mat(Lm)
assert all(inL(BmLm,omega1(b)) for b in Lm)
Gram=sp.Matrix([[sp.Rational(Bq(a,b).numerator,Bq(a,b).denominator) for b in Lm] for a in Lm])
detG=Gram.det()
# dual basis
Dual=BmLm*Gram.inv()
Ld=[[Fr(int(sp.fraction(Dual[i,j])[0]),int(sp.fraction(Dual[i,j])[1])) for i in range(4)] for j in range(4)]
# enumerate D=(L^-)'/L^-: elements 2^-a L^- mod L^- that lie in dual
A=3
D=[]; keys={}
for c in itertools.product(range(2**A),repeat=4):
    z=[sum(Fr(c[j],2**A)*Lm[j][i] for j in range(4)) for i in range(4)]
    if all(v2(Bq(z,b))>=0 for b in Lm):
        D.append(z)
assert len(D)==abs(detG), (len(D),detG)
def keyD(z):
    cc=coordsL(BmLm,z)
    return tuple(((x*2**A).numerator*pow((x*2**A).denominator,-1,2**(A+4)))%(2**A) for x in cc)
idx={keyD(z):i for i,z in enumerate(D)}
nD=len(D)
def trQa(beta,z): return beta.x*Qq(z)+beta.y*Bq(Jv(z),z)/(6*KK)
def frac2(q):
    q=Fr(q)
    if v2(q)>=0: return Fr(0)
    k=-v2(q); n=q.numerator; d=q.denominator; d_odd=d>>k
    return Fr((n*pow(d_odd,-1,2**k))%(2**k),2**k)
def e(q): return np.exp(2j*np.pi*float(frac2(q)))
# level k: smallest k with 2^k tr(beta Q_alpha) in Z for beta in O basis
lev=0
while not all(((2**lev)*trQa(b,z)).denominator==1 or v2((2**lev)*trQa(b,z))>=0 for b in Ob for z in D): lev+=1
def Mn(beta): return np.diag([e(trQa(beta,z)) for z in D])
def Mm(a):
    Mx=np.zeros((nD,nD))
    for z in D: Mx[idx[keyD(z)],idx[keyD(Oact_vec(a,z))]]=1
    return Mx
SGN=int(os.environ.get('SGN','1'))
EXTRA=int(os.environ.get('EXTRA','0'))
def Mw():
    Mx=np.zeros((nD,nD),dtype=complex)
    for i,x in enumerate(D):
        for j,y in enumerate(D):
            Mx[i,j]=e(SGN*Bq(x,y))
    return Mx/np.sqrt(nD)
def gkey(g,k): return tuple(c for ent in g for c in cls(ent,Ob,k))
def gmul(g,h):
    a,b,c,d=g; p,q,r_,s=h
    return (a*p+b*r_, a*q+b*s, c*p+d*r_, c*q+d*s)
lev=lev+EXTRA
Ok=elems_mod(lev); Uk=[u for u in Ok if isunit(u)]
GENS=[((K(1),b,K(0),K(1)),Mn(b)) for b in Ob]+[((u,K(0),K(0),u.inv()),Mm(u)) for u in elems_mod(1) if isunit(u)]+[((K(0),K(1),K(-1),K(0)),Mw())]
GENS+=[((u,K(0),K(0),u.inv()),Mm(u)) for u in Uk[:6]]
I4=(K(1),K(0),K(0),K(1))
table={gkey(I4,lev):(I4,np.eye(nD))}
fr=[table[gkey(I4,lev)]]; bad=0
while fr:
    nf=[]
    for (g,Mg) in fr:
        for (h,Mh) in GENS:
            gh=gmul(g,h); key=gkey(gh,lev); Mgh=Mg@Mh
            if key in table:
                if not np.allclose(table[key][1],Mgh,atol=1e-8): bad+=1
            else: table[key]=(gh,Mgh); nf.append((gh,Mgh))
    fr=nf
# phi_mu = char(L+mu), mu in L'/L reps (s,t): (0,s/2;t,0)
def phi_vec(s,t):
    mu=[Fr(0),Fr(s,2),Fr(t),Fr(0)]
    return np.array([1.0 if inL(BmL,[z[i]-mu[i] for i in range(4)]) else 0.0 for z in D])
zero_i=idx[keyD([Fr(0)]*4)]
def target(st,k):
    Mk=table[gkey(k,lev)][1]
    val=(Mk@phi_vec(*st))[zero_i]
    return val
if __name__=="__main__":
    print("m",M,"[L:L^-]",abs(BmL.det()/BmLm.det())**-1 if False else BmLm.det()/BmL.det(),"|D|",nD,"level",lev,"|SL2(O/2^lev)|",len(table),"bad",bad)
