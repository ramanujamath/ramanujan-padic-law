# Run from the repo root with SageMath (passagemath) installed.
# From F0 (weight 1, type of N_Delta) build F = F0 (x) phi01^A - x * theta_P (x) phi_{-2,1}^A E4^{A/2}... on L0 = Z lambda + N_Delta,
# push to L_M = U + <-2M>, and hand to WeilRep([[-2M]]).
from sage.all import *
import sys, itertools
sys.path.insert(0,'weilrep')  # clone of https://github.com/btw-47/weilrep
from weilrep import *
Dl=int(sys.argv[1]); d1=int(sys.argv[2]); lam=vector(QQ,eval(sys.argv[3])); PREC=QQ(sys.argv[4]) if len(sys.argv)>4 else QQ(4)
A=abs(Dl); M=3*A
F0=load('data/anomalous/F0_%d_%d.sobj'%(Dl,d1))
def fm(x,m=1): x=QQ(x); return x-m*floor(x/m)
# ---- L_M: (a,b,c), Q=ac-M b^2 ----
def BM(x,y): return x[0]*y[2]+x[2]*y[0]-2*M*x[1]*y[1]
def QM(x): return x[0]*x[2]-M*x[1]**2
assert QM(lam)==A
K=pari.matkerint(pari.matrix(1,3,[lam[2],-2*M*lam[1],lam[0]]))
u1=vector(QQ,[K[i,0] for i in range(3)]); u2=vector(QQ,[K[i,1] for i in range(3)])
GU=matrix(QQ,[[BM(a,b) for b in (u1,u2)] for a in (u1,u2)])
# abstract N_Delta: basis (A n1, A n2), Gram A*GN with GN=[[-2,-3],[-3,-6]]
GNd=A*matrix(QQ,[[-2,-3],[-3,-6]])
# find T in GL2(Z) with T^t GU T = GNd
T=None
R=12
for a,b,c,d in itertools.product(range(-R,R+1),repeat=4):
    if a*d-b*c in (1,-1):
        Tm=matrix(QQ,[[a,b],[c,d]])
        if Tm.transpose()*GU*Tm==GNd: T=Tm; break
assert T is not None, 'no isometry found'
e1=T[0,0]*u1+T[1,0]*u2; e2=T[0,1]*u1+T[1,1]*u2   # images of A n1, A n2
print('isometry found', T.list())
# F0 key y=(y1,y2): nu = y1 n1 + y2 n2 = (y1/A)(A n1) + (y2/A)(A n2)  -> vector in V_M
def nu_vec(y): return (y[0]/A)*e1+(y[1]/A)*e2
# ---- Jacobi forms phi_{0,1}^A, phi_{-2,1}^A E4^{?} ----
QN=int(PREC)+4
from fractions import Fraction as Fr
def mul(X,Y):
    Z={}
    for (n1_,r1),a in X.items():
        for (n2_,r2),b in Y.items():
            if n1_+n2_<QN: Z[(n1_+n2_,r1+r2)]=Z.get((n1_+n2_,r1+r2),0)+a*b
    return {k:v for k,v in Z.items() if v!=0}
prd={(0,0):ZZ(1)}
for n in range(1,QN):
    for s in (1,-1):
        f={(0,0):ZZ(1),(n,s):ZZ(-1)}; prd=mul(prd,mul(f,f))
    inv={(n*k,0):binomial(k+3,3) for k in range(0,QN//n+1)}
    prd=mul(prd,inv)
phm=mul(prd,{(0,1):1,(0,0):-2,(0,-1):1})
wpq={}
for n in range(1,QN):
    for dd in divisors(n):
        for r,c in ((dd,1),(0,-2),(-dd,1)): wpq[(n,r)]=wpq.get((n,r),0)+dd*c
ph0=phm.copy()
for k,v in mul(phm,wpq).items(): ph0[k]=ph0.get(k,0)+12*v
for k,v in prd.items(): ph0[k]=ph0.get(k,0)+12*v
ph0={k:v for k,v in ph0.items() if v!=0}
def power(X,e):
    Y={(0,0):ZZ(1)}
    for _ in range(e): Y=mul(Y,X)
    return Y
G1=power(ph0,A)
E4={(n,0):(240*sigma(n,3) if n else 1) for n in range(QN)}
G2=mul(power(phm,A),power(E4,A//2) if A%2==0 else mul(power(E4,(A-3)//2),{(n,0):(-504*sigma(n,5) if n else 1) for n in range(QN)}) )
# weight check: phm^A weight -2A; need weight 0 total -> multiply by M_{2A}: E4^{A/2} (A even) or E4^{(A-3)/2}E6 (A odd)
print('phi01^A(tau,0) =', sum(v for (n,r),v in G1.items() if n==0))
def jac_to_vec(J):   # component mu mod 2A -> {exponent: coef}, exponent n - r^2/(4A)
    out={}
    for (n,r),c in J.items():
        e=QQ(n)-QQ(r*r)/(4*A)
        mu=r%(2*A)
        out.setdefault(mu,{}); out[mu][e]=out[mu].get(e,0)+c
    return out
g1=jac_to_vec(G1); g2=jac_to_vec(G2)
# theta_P for P = N_Delta(-1): components nu -> sum over x in nu+N_Delta of q^{-Q_{N_Delta}(x)}
GN=matrix(QQ,[[-2,-3],[-3,-6]])
def QNd(y):  # Q_{N_Delta}(nu) for nu=y1 n1+y2 n2 :  (nu^T GN nu)/2 / A
    y=vector(QQ,y); return (y*GN*y)/2/A
theta={}
for y in F0.keys() | set():
    pass
ys=set()
GNi=GN.inverse()
for i in range(3*A):
    for j in range(3*A):
        y=i*GNi.column(0)+j*GNi.column(1); ys.add((fm(y[0],A),fm(y[1],A)))
B_=12
for y in ys:
    comp={}
    for a,b in itertools.product(range(-B_,B_+1),repeat=2):
        yy=vector(QQ,[y[0]+A*a,y[1]+A*b]); e=-QNd(yy)
        if e<=PREC+3: comp[e]=comp.get(e,0)+1
    theta[y]=comp
# ---- tensor on L0 = Z lambda + N_Delta, then push to L_M ----
# component of L0'/L0: (mu mod 2A for Z lambda with lambda' = lambda/(2A)), y for N_Delta
def tensor(Fn, gj, PR):
    T_={}
    for y,cf in Fn.items():
        for mu,cg in gj.items():
            comp={}
            for e1,c1 in cf.items():
                for e2,c2 in cg.items():
                    if e1+e2<=PR: comp[e1+e2]=comp.get(e1+e2,0)+c1*c2
            comp={e:c for e,c in comp.items() if c}
            if comp: T_[(mu,y)]=comp
    return T_
Fa=tensor(F0,g1,PREC); Fb=tensor(theta,g2,PREC)
c0a=sum(c.get(0,0) for k,c in Fa.items() if k[0]==0 and k[1]==(0,0))
c0b=sum(c.get(0,0) for k,c in Fb.items() if k[0]==0 and k[1]==(0,0))
print('constant terms: F0 x g1 ->',c0a,'; theta x g2 ->',c0b)
xcor=c0a/c0b if c0b else 0
F={}
for k in set(Fa)|set(Fb):
    comp={}
    for e,c in Fa.get(k,{}).items(): comp[e]=comp.get(e,0)+c
    for e,c in Fb.get(k,{}).items(): comp[e]=comp.get(e,0)-xcor*c
    comp={e:c for e,c in comp.items() if c}
    if comp: F[k]=comp
print('correction factor x =',xcor,' denominators of F:',set(QQ(c).denominator() for comp in F.values() for c in comp.values()))
# push forward: vector of (mu,y) in V_M: mu/(2A)*lam + nu_vec(y); keep if in L_M' i.e. a,c integral, b in (1/2M)Z ; gamma = b mod 1
Fup={}
for (mu,y),comp in F.items():
    v=QQ(mu)/(2*A)*lam+nu_vec(y)
    if v[0] in ZZ and v[2] in ZZ and (2*M*v[1]) in ZZ:
        gam=fm(v[1])
        d=Fup.setdefault(gam,{})
        for e,c in comp.items(): d[e]=d.get(e,0)+c
Fup={g:{e:c for e,c in d.items() if c} for g,d in Fup.items()}
print('L_M components hit:',len(Fup))
# exponents check: should be = -Q(gamma) or +Q mod 1 with Q(gamma) = -M b^2
mis=[(g,e) for g,d in Fup.items() for e in d if (e - M*g*g) not in ZZ and (e+M*g*g) not in ZZ]
print('exponent mismatches',len(mis))
print('principal part of F_up:',sorted([(e,g,c) for g,d in Fup.items() for e,c in d.items() if e<0]))
print('constant term at 0:',Fup.get(0,{}).get(0))
save((Fup,xcor),'data/anomalous/Fup_%d_%d.sobj'%(Dl,d1))
