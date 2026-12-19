# Run from the repo root with SageMath (passagemath) installed.
# Build F0 = <psi_Delta(f)_{P+N}, theta~_P> for the level-3 lattice at P_{-3}.
from sage.all import *
import sys, json, subprocess, itertools
sys.path.insert(0,'weilrep')  # clone of https://github.com/btw-47/weilrep
Dl=int(sys.argv[1]); d1=int(sys.argv[2]); r=int(sys.argv[3]); PREC=QQ(sys.argv[4]) if len(sys.argv)>4 else QQ(6)
A=abs(Dl)
# ---- Jacobi form f (index 3, weight 0) : coefficients C[(D, mu mod 6)] ----
pc={21:(-21,3),13:(-13,1),12:(-12,0)}[d1]
out=subprocess.run(['python3','scripts/a2_level3_input_json.py',str(pc[0]),str(pc[1])],capture_output=True,text=True).stdout
C=json.loads([l for l in out.splitlines() if l.startswith('[[')][0])     # list of [n,r,num,den]
coef={}
for n,rr,a,b in C:
    D=12*n-rr*rr; coef[(D,rr%6)]=QQ(a)/QQ(b)
def fcoef(mu,expo):   # coefficient of q^expo in f_mu, expo = D/12
    D=12*expo
    if D not in ZZ: return 0
    return coef.get((ZZ(D),mu%6),0)
# ---- lattice ----
def Bf(x,y): return x[0]*y[2]+x[2]*y[0]-6*x[1]*y[1]
def Qf(x): return x[0]*x[2]-3*x[1]**2
delta=vector(QQ,[1,-QQ(1)/2,1]); n1=vector(QQ,[1,0,-1]); n2=vector(QQ,[0,1,-3])
GN=matrix(QQ,[[Bf(a,b) for b in (n1,n2)] for a in (n1,n2)])
GNi=GN.inverse()
def inLprime(v): return v[0] in ZZ and v[2] in ZZ and (6*v[1]) in ZZ
def fm(x): x=QQ(x); return x-A*floor(x/A)
def mod8L(v):   # canonical rep of v mod A*L : a,c mod A, b mod A
    return (fm(v[0]),fm(v[1]),fm(v[2]))
def chi(v):   # generalized genus character chi_Delta of Alfes-Ehlen (3.1), N=3: AE form (A,B,C)=(c,6b,a); n represented by [N1 A, B, N2 C], N1 N2 = 3
    a,b,c=v[0],6*v[1],v[2]; a=ZZ(a); b=ZZ(b); c=ZZ(c)
    disc=b**2-12*a*c
    if disc % Dl !=0: return 0
    if not is_square(Mod(ZZ(disc//Dl),12)): return 0
    if gcd([a,b,c,Dl])>1: return 0
    for (Aq,Bq,Cq) in ((3*c,b,a),(c,b,3*a)):
        for x,y in itertools.product(range(-25,26),repeat=2):
            nn=Aq*x*x+Bq*x*y+Cq*y*y
            if nn!=0 and gcd(nn,Dl)==1: return kronecker_symbol(Dl,abs(nn))*(1 if nn>0 else kronecker_symbol(Dl,-1))
    raise ValueError('no rep')
def Qh(mu): return -QQ(mu*mu)/12
# psi(f)_v as dict exponent->coef
def psi_comp(v):
    mu_v=ZZ(6*v[1])%6     # pi(v) in L'/L  (b mod 1 -> mu = 6b mod 6)
    ch=chi(v)
    if ch==0: return {}
    QD=Qf(v)/A
    res={}
    for mu in range(6):
        if (r*mu-mu_v)%6==0 and (QD+Qh(mu)) in ZZ:
            for D in range(-21,ZZ(12*PREC)+1):
                c=fcoef(mu,QQ(D)/12)
                if c: res[QQ(D)/12]=res.get(QQ(D)/12,0)+ch*c
    return res
# components nu of N_Delta'/N_Delta = N'/(A N): y in GNi*Z^2 mod A
gensN=[GNi.column(0),GNi.column(1)]
nus=set()
for i in range(3*A):
    for j in range(3*A):
        y=i*gensN[0]+j*gensN[1]
        nus.add((fm(y[0]),fm(y[1])))
nus=sorted(nus); print('#N_Delta discr group',len(nus),flush=True)
F0={}
for y in nus:
    nu=y[0]*n1+y[1]*n2
    comp={}
    for k in range(-2*A*2,2*A*2):     # p = k*delta, P_Delta'=Z delta, P_Delta = 2A Z delta
        pass
    for k in range(2*A):
        v=k*delta+nu
        if not inLprime(v): continue
        pf=psi_comp(v)
        if not pf: continue
        # theta~_k = sum_{x = k mod 2A} x * q^{x^2/(4A)}  (normalization constant c_theta omitted)
        for x in range(k-2*A*8,k+2*A*8+1,2*A):
            e2=QQ(x*x)/(4*A)
            if e2>PREC+2: continue
            for e1,c in pf.items():
                e=e1+e2
                if e<=PREC: comp[e]=comp.get(e,0)+c*x
    comp={e:c for e,c in comp.items() if c!=0}
    if comp: F0[y]=comp
print('nonzero components',len(F0))
QN_=lambda y: -(y*GN*y)/2*A   # Q_{N_Delta}(nu) = Q(nu)/A with nu in N' ; Q_N(nu)= nu^T GN nu/2 ; scaled: N_Delta=A N with Q/A -> Q(nu)/A?? 
bad=0
for y,comp in F0.items():
    yv=vector(QQ,y)
    qn=(yv*GN*yv)/2/A    # Q_{N_Delta}(nu) where nu as element of V: Q(nu)/A
    for e in comp:
        if (e+qn) not in ZZ: bad+=1
print('exponent mismatches (e = -Q_NDelta(nu) mod 1 expected):',bad)
prin=sorted([(e,y,c) for y,comp in F0.items() for e,c in comp.items() if e<0])
print('principal part:',prin[:40])
print('constant terms:',[(y,comp.get(0)) for y,comp in F0.items() if comp.get(0)])
dens=set(QQ(c).denominator() for comp in F0.values() for c in comp.values())
print('coefficient denominators:',dens)
save(F0,'data/anomalous/F0_%d_%d.sobj'%(Dl,d1))
