"""The natural truncation of a C-family series and the anomaly (thm:natural, lem:Sr, obs:natural, rem:nat in sec/digits.tex; 2026-12-19).
  S_nat = sum_{n<2p}(A+Bn)v_n z^n - v_1 z^p Sr,   Sr = sum_{k<p}(A+B(p+k)) r_k(p) z^k,   Ss = sum_{k<p}(A+B(p+k)) vs_k(p) z^k,
  r, vs = the solutions of the deformed recurrence at w = p with (r_{-1},r_0) = (0,1), (vs_{-1},vs_0) = (1,0).
Exactly S_nat = S_p + d1 + d2 with d1 = (v_p-v_1) z^p Sr, d2 = v_{p-1} z^p Ss.  Checks, at primes 11 <= p < PMAX:
  (nat)  S_nat == chi_D(p) p A + c (1 - 6cz/b) p^3 L(3-p,chi_D)  (mod p^4), c = the coefficient of obs:eisc;
  (Sr)   Sr == chi_D(p) p (A+B)  (mod p^2)                      [lem:Sr];
  (alpha) (v_p-v_1)/p^2 == kappa chi_d(p) L(3-p,chi_d) (mod p) with (d,kappa) = (-3,9),(-4,32),(-3,90),(-3,27) for (10,3,9),L8,(17,6,72),L9;
  (d2)   d2 == (v_{p-1}/p) z^p p^2 [4c T1 + p(4c B T0 + T1')]  (mod p^4), T1 = sum (A+Bk)s_k z^k, T0 = sum s_k z^k, T1' = sum (A+Bk) psi'_k(0) z^k;
  (L8)   for L8 at 1/64: d2 == chi(p) p (1 - 2^{1-p}) + p^3 L(3-p,chi_{-4})  (mod p^4).
Usage: python3 conjB_natural_truncation.py PMAX [PMAX_L8]"""
import sys, os, re; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy
from anomalous_catalogue import SERIES
from conjB_eis_series import Lval
from conjB_anomaly_split import seqs
def md(x,m): x=Fr(x); return x.numerator*pow(x.denominator,-1,m)%m
DATA=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data','anomalous','conjB_eisenstein_c.txt')
cfit={}
for l in open(DATA):
    m=re.match(r'^(\d+) .* D=(-?\d+) .* fit (\S+)',l)
    if m: cfit[int(m.group(1))]=(int(m.group(2)),Fr(m.group(3)))
cfit[60]=(-15,Fr(7,2))   # Leg54 at -1/3267: the coefficient 7/2 of obs:eisc (the published fit 1/5 is not determined, see obs:eisc)
ALPHA={(10,3,9):(-3,9),(12,4,32):(-4,32),(17,6,72):(-3,90),(9,3,27):(-3,27)}
def one(i,p):
    fam,z,A,B,D0=SERIES[i]; a,b,c=map(int,re.findall(r'\(([-0-9,]+)\)',fam)[-1].split(','))
    D,cz=cfit[i]; mod=p**4
    V=seqs(a,b,c,Fr(0),2*p,(Fr(0),Fr(1)))
    R=seqs(a,b,c,Fr(p),p,(Fr(0),Fr(1))); S=seqs(a,b,c,Fr(p),p,(Fr(1),Fr(0)))
    Sp=sum((A+B*n)*V[n]*z**n for n in range(p)); S2=Sp+sum((A+B*n)*V[n]*z**n for n in range(p,2*p))
    Sr=sum((A+B*(k+p))*R[k]*z**k for k in range(p)); Ss=sum((A+B*(k+p))*S[k]*z**k for k in range(p))
    nat=md(S2-V[1]*z**p*Sr,mod); chi=int(sympy.kronecker_symbol(D,p)); L=Lval(D,p)
    out={}
    out['nat']=(nat-chi*p*A-md(cz*(1-Fr(6*c,b)*z),mod)*p**3*L)%mod==0
    out['Sr']=(md(Sr,p*p)-chi*p*(A+B))%(p*p)==0
    out['split']=(md(S2-V[1]*z**p*Sr,mod)-md(Sp,mod)-md((V[p]-V[1])*z**p*Sr,mod)-md(V[p-1]*z**p*Ss,mod))%mod==0
    if (a,b,c) in ALPHA:
        d,ka=ALPHA[(a,b,c)]; out['alpha']=(md((V[p]-V[1])/p**2,p)-ka*int(sympy.kronecker_symbol(d,p))*Lval(d,p))%p==0
    return out
def d2check(i,p):
    fam,z,A,B,D0=SERIES[i]; a,b,c=map(int,re.findall(r'\(([-0-9,]+)\)',fam)[-1].split(','))
    mod=p**4
    V=seqs(a,b,c,Fr(0),p+1,(Fr(0),Fr(1))); S=seqs(a,b,c,Fr(p),p,(Fr(1),Fr(0)))
    d2=md(V[p-1]*z**p*sum((A+B*(k+p))*S[k]*z**k for k in range(p)),mod)
    # psi_k(w) = vs_k(w)/w as a power series in w to order 2 (exact rationals): propagate (value, derivative)
    # vs_0 = 0, vs_{-1} = 1; write vs_k = w*(P_k + Q_k w + O(w^2)), vs_{-1} = 1 (not divisible by w)
    # recurrence coefficients as polynomials in w: alpha_k(w) y_{k-1} - beta_k(w) y_{k-2}, divided by (k+w)^3
    # exact derivative via sympy
    w=sympy.Symbol('w')
    prev2=sympy.Integer(1); prev=sympy.Integer(0)  # vs_{-1}, vs_0 as series in w (exact rational functions)
    vs=[prev]
    for n in range(1,p):
        x=n+w
        val=sympy.expand(sympy.series((2*(2*x-1)*(a*(x-1)**2+a*(x-1)+b)*prev-4*c*(x-1)*(2*x-3)*(2*x-1)*prev2)/x**3,w,0,3).removeO())
        prev2,prev=prev,val; vs.append(val)
    psi0=[Fr(str(sympy.Rational(v.coeff(w,1)))) for v in vs]; psi1=[Fr(str(sympy.Rational(v.coeff(w,2)))) for v in vs]
    s=[x/(4*c) for x in psi0]
    T1=sum((A+B*k)*s[k]*z**k for k in range(p)); T0=sum(s[k]*z**k for k in range(p)); T1d=sum((A+B*k)*psi1[k]*z**k for k in range(p))
    rhs=md(V[p-1]/p*z**p,mod)*p**2*(md(4*c*T1,p*p)+p*md(4*c*B*T0+T1d,p))%mod
    return (d2-rhs)%mod==0, d2
if __name__=='__main__':
    PMAX=int(sys.argv[1]); PL8=int(sys.argv[2]) if len(sys.argv)>2 else PMAX
    tot={}
    for i in sorted(cfit):
        fam,z,A,B,D0=SERIES[i]; a,b,c=map(int,re.findall(r'\(([-0-9,]+)\)',fam)[-1].split(','))
        D,cz=cfit[i]; cnt={}; bad=[]
        for p in sympy.primerange(11,PMAX):
            if (z.numerator*z.denominator*A*B*D*c*b*(1-4*a*z+16*c*z*z).numerator*cz.numerator*cz.denominator)%p==0: continue
            o=one(i,p)
            for k,v in o.items():
                cnt.setdefault(k,[0,0]); cnt[k][0 if v else 1]+=1
                if not v: bad.append((k,p))
        print(i,fam,z,'D=%d c=%s'%(D,cz),' '.join('%s %d/%d'%(k,v[0],v[0]+v[1]) for k,v in cnt.items()),'fail',bad[:5],flush=True)
    # d2 expansion on a few series, small primes
    for i in (29,24,12):
        ok=sum(d2check(i,p)[0] for p in sympy.primerange(11,60) if SERIES[i][1].denominator%p and SERIES[i][1].numerator%p)
        print('d2 expansion',i,SERIES[i][:2],'ok at',ok,'primes 11<=p<60',flush=True)
    # L8 at 1/64: d1 and d2 separately
    okd=0; n=0
    for p in sympy.primerange(11,PL8):
        mod=p**4; chi=int(sympy.kronecker_symbol(-4,p)); L=Lval(-4,p)
        a,b,c=12,4,32; z=Fr(1,64); A,B=1,6
        V=seqs(a,b,c,Fr(0),p+1,(Fr(0),Fr(1))); R=seqs(a,b,c,Fr(p),p,(Fr(0),Fr(1))); S=seqs(a,b,c,Fr(p),p,(Fr(1),Fr(0)))
        d1=md((V[p]-V[1])*z**p*sum((A+B*(k+p))*R[k]*z**k for k in range(p)),mod)
        d2=md(V[p-1]*z**p*sum((A+B*(k+p))*S[k]*z**k for k in range(p)),mod)
        tw=chi*p*(1-2*pow(pow(2,p,mod),-1,mod))%mod
        n+=1; okd+=((d1-md(Fr(7,2),mod)*p**3*L)%mod==0 and (d2-tw-p**3*L)%mod==0)
    print('L8 at 1/64: d1 == (7/2)p^3 L and d2 == chi p (1-2^{1-p}) + p^3 L at',okd,'of',n,'primes 11<=p<%d'%PL8)
