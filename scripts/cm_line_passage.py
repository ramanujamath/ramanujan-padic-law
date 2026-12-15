"""Check the mod p^4 passage formula
  S_p = lam*A - ((A+B th)(Phi00-G0))(z) - p*B*m0(z^p)*Phi02(z) - p^3*m0(z)*[ q^2/2*(c1/p) + q*(c2/p^2) ]  (mod p^4)
with c = b0*Phi(z), q = Fermat quotient of z, m0(x) = (2b x - 12c x^2)/a(x)."""
import sys
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import cm_line_cfamily as C, h1_frobenius as H
from fractions import Fraction as Fr
from anomalous_catalogue import SERIES
def run(i,p,K=4):
    C.P=p; mod=p**K
    fam,z,A,B,D=SERIES[i]
    a,b,c=tuple(int(t) for t in __import__('re').findall(r'\(([-0-9,]+)\)',fam)[-1].split(','))
    m=(K+1)*p; M=2*m+(K+3)*p
    Phi=C.frob_rows(a,b,c,p,M); ap=C.ax_poly(a,c); zm=C.md(z,mod)
    am_z=pow(C.md(1-4*a*z+16*c*z*z,mod),m,mod)
    def ev(S):
        Nn,d=C.reconstruct_eval(S,ap,z,p,K,M,m); assert d<M-p
        return sum(Nn[n]*pow(zm,n,mod) for n in range(d+1))*pow(am_z,-1,mod)%mod
    rp=H.r_coeffs(a,b,c,p,3,scale=p)
    G0=[rp[n][0] if n<p else Fr(0) for n in range(M)]
    D00=[Phi[0][0][n]-G0[n] for n in range(M)]
    VD=ev([(A+B*n)*D00[n] for n in range(M)])
    Pz=[[ev(Phi[r][s]) for s in range(3)] for r in range(3)]
    c_=[(A*Pz[0][s]+B*Pz[1][s])%mod for s in range(3)]
    m0=lambda x:(2*b*x-12*c*x*x)/(1-4*a*x+16*c*x*x)
    q=C.md((z**(p-1)-1)/p,p)
    v=H.r_coeffs(a,b,c,p,1); Sp=C.md(sum((A+B*n)*v[n][0]*z**n for n in range(p)),mod)
    div=(c_[1]%p==0 and c_[2]%(p*p)==0)
    lam=None
    for L in (p,-p):
        rhs=(L*A - VD - p*B*C.md(m0(z**p),mod)*Pz[0][2] - p**3*C.md(m0(z),mod)*((q*q*pow(2,-1,p)*(c_[1]//p) + q*(c_[2]//(p*p)))%p))%mod
        if (rhs-Sp)%mod==0: lam=L
    # also check c0 identity
    ok0=(c_[0]-(Sp+VD+p*B*C.md(m0(z**p),mod)*Pz[0][2]))%mod
    print(fam,z,'p',p,'formula holds with lambda =',lam,' chi_D(p)p =',__import__('sympy').jacobi_symbol(D%p if D%p else p,p)*p if D%4 in (0,1) else '?', ' c0-identity residual',ok0,' columns divisible',div)
for i in map(int,sys.argv[2:]):
    for p in (7,11,13,17,19,23):
        try: run(i,p,int(sys.argv[1]))
        except Exception as e: print(i,p,'skip',type(e).__name__)
