"""Descent for (17,6,72), L9, Leg54 (prop:descent).  In the coordinate tau~ = tau - 1/2:
(1) h~(tau) := h(tau+1/2) lies in M_4(Gamma_0(M)), M = 6, 9, 3 (exact identity of E_4-combinations, checked to q^79);
(2) -t(tau+1/2) is the classical Hauptmodul t~ of Gamma_0(M) (eta quotient, checked to q^59 by conjB_find_eta);
(3) for each eta in H (Atkin-Lehner W_e of level 6; {1, W9, T_{1/3}W9T_{2/3}, T_{2/3}W9T_{1/3}} for level 9; {1,W3} for level 3):
    h~|_4 eta = chi(eta) h~ EXACTLY, by comparing constant terms at all cusps of Gamma_0(M) (an Eisenstein form with vanishing constant
    terms is 0); CT_s(E_4|g) = (A/D)^2 with A = gcd(g (a,c)^T), D = det g / A for s = a/c;
(4) x(-t~) is H-invariant (numerically at 20 points), and chi(eta) is the sign of sqrt(P(x)) under eta (numerically)."""
import math, cmath, itertools, random
from fractions import Fraction as F
import sympy as sp
FAM={(17,6,72):(6,{1:'-1/24',2:'7/12',3:'3/8',4:'-2/3',6:'-21/4',12:'6'},{1:-5,2:1,3:-1,6:5}),
     (9,3,27):(9,{1:'-1/40',2:'9/20',3:'21/20',4:'-2/5',6:'-189/10',9:'-81/40',12:'84/5',18:'729/20',36:'-162/5'},{1:-3,9:3}),
     (54,21,729):(3,{1:'-1/10',2:'9/5',3:'-9/10',4:'-8/5',6:'81/5',12:'-72/5'},{1:-12,3:12})}
NQ=80
def E4c(d):
    e=[F(0)]*NQ; e[0]=F(1)
    for m in range(1,NQ):
        if m%d==0: e[m]=F(240*sp.divisor_sigma(m//d,3))
    return e
def AL(e,M):
    m=M//e
    def eg(x,y):
        if y==0: return (x,1,0)
        g,s,t=eg(y,x%y); return (g,t,s-(x//y)*t)
    for c in range(1,60):
        if math.gcd(e,m*c)==1:
            _,d,mb=eg(e,m*c); return (F(e),F(-mb),F(M*c),F(e*d))
def mul(A,B):
    a,b,c,d=A; e,f,g,h=B; return (a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h)
def intprim(g):
    den=math.lcm(*[x.denominator for x in g]); v=[int(x*den) for x in g]; gg=math.gcd(*v); return [x//gg for x in v]
def CT(terms,a,c):
    s=F(0)
    for coef,g in terms:
        A_,B_,C_,D_=intprim(g); det=A_*D_-B_*C_
        A=math.gcd(A_*a+B_*c, C_*a+D_*c); D=F(det,A)
        s+=coef*F(A)**2/D**2
    return s
def cusps(M):
    out=[]
    for c in sp.divisors(M):
        g=math.gcd(c,M//c)
        for a in range(0,max(g,1)*M+1):
            if math.gcd(a,c)==1 and len([x for x in out if x[1]==c and (x[0]-a)%g==0])==0: out.append((a,c))
    return out
sig3=[0]+[sum(k**3 for k in range(1,n+1) if n%k==0) for n in range(1,801)]
def E4n(tau):
    q=cmath.exp(2j*math.pi*tau); s=1; qn=q
    for n in range(1,800):
        s+=240*sig3[n]*qn; qn*=q
        if abs(qn)<1e-18: break
    return s
def eta(tau):
    q=cmath.exp(2j*math.pi*tau); p=1; qn=q
    for n in range(1,800):
        p*=(1-qn); qn*=q
        if abs(qn)<1e-18: break
    return cmath.exp(2j*math.pi*tau/24)*p
random.seed(1)
FAM2={(10,3,9):(6,{1:'-1/30',2:'2/15',3:'-3/10',6:'6/5'},{1:4,2:-8,3:-4,6:8},['W2','W3','W6']),
      (12,4,32):(8,{1:'-1/30',2:'11/30',4:'-22/15',8:'32/15'},{1:4,2:-10,4:2,8:4},['W8','T1/2.W8.T1/2','W8.T1/2.W8.T1/2']),
      (32,12,256):(4,{1:'-1/15',2:'16/15'},{1:8,2:-24,4:16},['W4.T1/2.W4']),
      (7,2,-8):(6,{1:'-1/40',2:'-1/10',3:'9/40',6:'9/10'},{1:3,2:-3,3:-9,6:9},['W2','W3','W6']),
      (11,3,-1):(5,{1:'-1/24',5:'25/24'},None,['W5'])}
def word(w,M):
    g=(F(1),F(0),F(0),F(1))
    for x in w.split('.'):
        if x.startswith('W'): y=AL(int(x[1:]),M)
        else:
            j,k=map(int,x[1:].split('/')); y=(F(1),F(j,k),F(0),F(1))
        g=mul(g,y)
    return g
for fam,(M,gam,tr,words) in FAM2.items():
    base=[(F(v)/d**2,(F(d),F(0),F(0),F(1))) for d,v in gam.items()]
    res=[]
    for w in words:
        g=word(w,M); terms=[(co,mul(gd,g)) for co,gd in base]
        cts=[(CT(terms,a_,c_),CT(base,a_,c_)) for a_,c_ in cusps(M)]
        ratios=set(x/y for x,y in cts if y!=0); zeros=all(x==0 for x,y in cts if y==0)
        res.append((w,list(ratios)[0] if len(ratios)==1 and zeros else 'FAIL'))
    print(fam,'(unshifted, level %d) constant terms: h|eta = chi h with'%M,res)
for fam,(M,gam,tr) in FAM.items():
    a,b,c=fam
    h=[sum(F(v)*E4c(d)[n] for d,v in gam.items()) for n in range(NQ)]
    ht=[h[n]*(-1)**n for n in range(NQ)]
    ds=sp.divisors(M)
    A=sp.Matrix([[E4c(d)[n] for d in ds] for n in range(NQ)]); sol,par=A.gauss_jordan_solve(sp.Matrix(ht))
    gt={d:F(str(sol[i])) for i,d in enumerate(ds) if sol[i]!=0}
    print(fam,'(1) h(tau+1/2) =',' + '.join('%s E4(%dtau)'%(v,d) for d,v in gt.items()),'(exact to q^%d; Sturm bound for Gamma_0(%d) is %s)'%(NQ-1,4*M if M!=9 else 36, F(4,12)*4*M*math.prod(1+F(1,p) for p in sp.primefactors(4*M))))
    H={'id':(F(1),F(0),F(0),F(1))}
    for e in ds:
        if e>1 and math.gcd(e,M//e)==1: H['W%d'%e]=AL(e,M)
    if M==9:
        W=AL(9,9); H['T1/3W9T2/3']=mul(mul((F(1),F(1,3),F(0),F(1)),W),(F(1),F(2,3),F(0),F(1))); H['T2/3W9T1/3']=mul(mul((F(1),F(2,3),F(0),F(1)),W),(F(1),F(1,3),F(0),F(1)))
    base=[(v/d**2,(F(d),F(0),F(0),F(1))) for d,v in gt.items()]
    tt=lambda tau: math.prod(eta(d*tau)**e for d,e in tr.items())
    X=lambda tau:(lambda t: t*(1-a*t+c*t*t)/(1-c*t*t)**2)(-tt(tau))
    Pt=lambda tau:(lambda t:(1-2*a*t+6*c*t*t-2*a*c*t**3+c*c*t**4)/(1-c*t*t)**2)(-tt(tau))
    for nm,g in H.items():
        terms=[(co,mul(gd,g)) for co,gd in base]
        cts=[(CT(terms,a_,c_),CT(base,a_,c_)) for a_,c_ in cusps(M)]
        ratios=set(x/y if y!=0 else ('0' if x==0 else 'inf') for x,y in cts)
        chi=list(ratios)[0] if len(ratios)==1 else None
        # numeric: x-invariance and sqrtP sign
        errx=0; sg=set()
        for _ in range(20):
            tau=complex(random.uniform(-.5,.5),random.uniform(.25,.8))
            ga,gb,gc,gd=[float(x) for x in g]; t2=(ga*tau+gb)/(gc*tau+gd)
            errx=max(errx,abs(X(t2)/X(tau)-1)); sg.add(round((Pt(t2)/Pt(tau)).real))
        print('   ',nm,'(3) constant terms: h~|eta = chi h~ with chi =',chi,' (4) x-invariance err %.1e'%errx,'sqrtP sign',sg)
