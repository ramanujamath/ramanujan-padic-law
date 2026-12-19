"""Exact proof of prop:descent(2) for seven of the eight C-families (L5 is classical, see the paper): on X_0(M), with the
Hauptmodul t~ (an eta quotient) and x~ = x(s t~), every element eta of H acts on t~ by an explicit Moebius map mu_eta, and
x(s mu_eta(T)) = x(s T) identically in T; also sqrt(P) changes by the sign chi(eta).
 - T_{j/k}: t~(tau+j/k) is computed exactly as a q-series over Q(zeta_k), and mu is found by exact linear algebra and checked to q^40;
 - W_e: t~|W_e = C * t~_e with t~_e the eta quotient with exponents moved d -> d e/(d,e)^2 (transformation law of eta);
   t~_e = nu(t~) is found by exact linear algebra on q-series (checked to q^40, beyond the degree bound), and C is fixed by
   W_e^2 = 1 (trace of C*nu equal to 0) or, for e = M, by C = prod_d (M/d)^{r_d/2}; where W_e^2 = 1 does not fix C (nu = beta/(gamma t)),
   C is the constant of the transformation law of eta, whose square is rational, read off from a numerical evaluation.
Both sides of every identity are modular functions of degree <= 2 on X_0(M), so agreement to q^40 proves it."""
import math, cmath, itertools
import sympy as sp
from fractions import Fraction as F
T=sp.Symbol('T'); Q=42
z3=sp.Rational(-1,2)+sp.sqrt(-3)/2
FAM={'(10,3,9)':(6,{1:4,2:-8,3:-4,6:8},1,(10,3,9),['W2','W3','W6']),
     'L8':(8,{1:4,2:-10,4:2,8:4},1,(12,4,32),['W8','T1/2.W8.T1/2','W8.T1/2.W8.T1/2']),
     'Leg32':(4,{1:8,2:-24,4:16},1,(32,12,256),['W4.T1/2.W4']),
     '6A':(6,{1:3,2:-3,3:-9,6:9},1,(7,2,-8),['W2','W3','W6']),
     '(17,6,72)':(6,{1:-5,2:1,3:-1,6:5},-1,(17,6,72),['W2','W3','W6']),
     'L9':(9,{1:-3,9:3},-1,(9,3,27),['W9','T1/3.W9.T2/3','T2/3.W9.T1/3']),
     'Leg54':(3,{1:-12,3:12},-1,(54,21,729),['W3'])}
def etaq_series(r):
    lead=sum(d*e for d,e in r.items()); assert lead%24==0; sh=lead//24
    s=[sp.Integer(0)]*Q; s[0]=sp.Integer(1)
    for d,e in r.items():
        for n in range(1,Q):
            if d*n>=Q: break
            for _ in range(abs(e)):
                if e>0:
                    for i in range(Q-1,d*n-1,-1): s[i]-=s[i-d*n]
                else:
                    for i in range(d*n,Q): s[i]+=s[i-d*n]
    return sh,s   # series = q^sh * sum s[i] q^i
def mobius_fit(base,target):
    # base,target: (shift, coeffs); find (al,be,ga,de) with (ga*base+de)*target-(al*base+be)=0
    def mul(A,B):
        (sa,a),(sb,b)=A,B; out=[sp.Integer(0)]*Q
        for i in range(Q):
            if a[i]==0: continue
            for j in range(Q-i): out[i+j]+=a[i]*b[j]
        return (sa+sb,out)
    terms=[mul(base,target),target,base,(0,[sp.Integer(1)]+[sp.Integer(0)]*(Q-1))]
    signs=[1,1,-1,-1]
    lo=min(t[0] for t in terms); hi=lo+Q-3
    rows=[]
    for n in range(lo,hi):
        rows.append([sg*(t[1][n-t[0]] if 0<=n-t[0]<Q else 0) for t,sg in zip(terms,signs)])
    M=sp.Matrix(rows); ns=M.nullspace()
    assert len(ns)==1, len(ns)
    v=ns[0]; ga,de,al,be=[sp.nsimplify(sp.simplify(x)) for x in v]
    return sp.Matrix([[al,be],[ga,de]])
def AL(e,M):
    m=M//e
    def eg(x,y):
        if y==0: return (x,1,0)
        g,s,t=eg(y,x%y); return (g,t,s-(x//y)*t)
    for c in range(1,60):
        if math.gcd(e,m*c)==1:
            _,d,mb=eg(e,m*c); return (e,-mb,M*c,e*d)
def eta_num(tau):
    q=cmath.exp(2j*math.pi*tau); p=1; qn=q
    for n in range(1,900):
        p*=(1-qn); qn*=q
        if abs(qn)<1e-18: break
    return cmath.exp(2j*math.pi*tau/24)*p
def mob(Mx,t): return (Mx[0,0]*t+Mx[0,1])/(Mx[1,0]*t+Mx[1,1])
for name,(M,r,s,(a,b,c),words) in FAM.items():
    base=etaq_series(r)
    tnum=lambda tau: math.prod(eta_num(d*tau)**e for d,e in r.items())
    gen={}
    # translations
    for w in words:
        for g in w.split('.'):
            if g in gen: continue
            if g.startswith('T'):
                j,k=map(int,g[1:].split('/')); z=z3 if k==3 else sp.Integer(-1) if k==2 else None
                tgt=(base[0],[sp.expand(base[1][i]*z**(j*(i+base[0]))) for i in range(Q)])
                gen[g]=mobius_fit(base,tgt)
            else:
                e=int(g[1:]); re_={d*e//math.gcd(d,e)**2:x for d,x in r.items()}
                nu=mobius_fit(base,etaq_series(re_))
                A=AL(e,M); tau0=0.1371+0.5113j
                Cnum=tnum((A[0]*tau0+A[1])/(A[2]*tau0+A[3]))/math.prod(eta_num(d*tau0)**x for d,x in re_.items())
                if e==M: C=sp.nsimplify(sp.prod([sp.Rational(M,d)**sp.Rational(x,2) for d,x in r.items()]))
                elif nu[0,0]!=0: C=sp.nsimplify(-nu[1,1]/nu[0,0])
                else:
                    # C*nu is an involution for every C; C is the constant of the eta transformation law,
                    # a real number whose square is rational: recognize it from the numerical value
                    assert abs(Cnum.imag)<1e-10
                    C2=sp.nsimplify(Cnum.real**2,tolerance=1e-12,rational=True); C=sp.sign(Cnum.real)*sp.sqrt(C2)
                assert C is not None and abs(complex(C)-Cnum)<1e-8, (name,g,C,Cnum)
                gen[g]=sp.Matrix([[C,0],[0,1]])*nu
    X=lambda t: (s*t)*(1-a*s*t+c*(s*t)**2)/(1-c*(s*t)**2)**2
    Pt=lambda t: (1-2*a*s*t+6*c*(s*t)**2-2*a*c*(s*t)**3+c*c*(s*t)**4)/(1-c*(s*t)**2)**2
    out=[]
    for w in words:
        Mx=sp.eye(2)
        for g in w.split('.'): Mx=Mx*gen[g]
        mu=sp.simplify(mob(Mx,T))
        okx=sp.simplify(sp.together(X(mu)-X(T)))==0
        sg=sp.simplify(Pt(mu)/Pt(T))
        out.append((w,str(mu),okx,str(sg)))
    print(name,'M=%d'%M)
    for o in out: print('   ',o[0],': t ->',o[1],' x invariant:',o[2],' sqrtP sign:',o[3],flush=True)
