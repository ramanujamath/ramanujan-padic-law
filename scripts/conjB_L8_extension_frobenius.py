"""obs:L8extfrob in sec/digits.tex (2026-12-19). Frobenius structure of the extension L_3 S = x for L8 (C-family (12,4,32)).
Phi = Frobenius matrix of L_3 in the jet basis (cm_line_cfamily.frob_rows), Phi*F(x^p) = F(x).  With mu = chi_{-4}(p) p^2 and
eta in Z/p^K, xi = mu*S(x) - [Phi(x) S(x^p)]_0 - eta*F(x) (first jet component) is overconvergent (N/a(x)^m mod p^K of degree
well below the truncation) for exactly one eta; eta' = eta/(mu-1) is the extension constant.  Prints:
  eta' mod p^2 (= 0) and eta'/p^2 mod p against -chi(p) L(3-p,chi_{-4})/4;
  Xi = ((1+6 theta) xi)(1/64) mod p^K against chi(p) p^2 T1 (T1 = sum_{n<p}(1+6n) s_n 64^-n).
Needs p > 3K+5 (so that s_n, n < (3K+5)p, has p-adic valuation >= -2).  Slow (frob_rows).
Usage: python3 conjB_L8_extension_frobenius.py K p1 p2 ..."""
import sys, os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import cm_line_cfamily as C
from fractions import Fraction as Fr
import sympy
from conjB_companion_sums import parts
from conjB_eis_series import Lval
a,b,c=12,4,32
def seq(y0,y1,N):
    y=[Fr(y0),Fr(y1)]
    for n in range(2,N):
        P=2*(2*n-1)*(a*(n-1)**2+a*(n-1)+b); Q=4*c*(n-1)*(2*n-3)*(2*n-1)
        y.append((P*y[n-1]-Q*y[n-2])/n**3)
    return y
def run(p,K):
    chi=int(sympy.kronecker_symbol(-4,p)); C.P=p; mod=p**K
    m=(K+1)*p; M=2*m+(K+3)*p
    Phi=C.frob_rows(a,b,c,p,M); v=seq(1,8,M); s=seq(0,1,M)
    th=lambda S:[n*S[n] for n in range(len(S))]
    Sj=[s,th(s),th(th(s))]
    def atp(S):
        R=[Fr(0)]*M
        for n in range(0,(M-1)//p+1): R[n*p]=S[n]
        return R
    def smul(X,Y):
        R=[Fr(0)]*M
        for i,x in enumerate(X):
            if x:
                for k in range(M-i):
                    if Y[k]: R[i+k]+=x*Y[k]
        return R
    PS=[sum(t) for t in zip(*[smul(Phi[0][r],atp(Sj[r])) for r in range(3)])]
    mu=chi*p*p; xi=[mu*s[n]-PS[n] for n in range(M)]; ap=C.ax_poly(a,c)
    Nx,_=C.reconstruct_eval(xi,ap,Fr(1,64),p,K,M,m); NF,_=C.reconstruct_eval(v,ap,Fr(1,64),p,K,M,m)
    hi=range(M-2*p,M); n0=next(n for n in hi if NF[n]%p)
    eta=Nx[n0]*pow(NF[n0],-1,mod)%mod
    consistent=all((Nx[n]-eta*NF[n])%mod==0 for n in hi)
    deg=max([n for n in range(M) if (Nx[n]-eta*NF[n])%mod]+[0])
    etap=eta*pow(mu-1,-1,mod)%mod
    comb=[(1+6*n)*(xi[n]-eta*v[n]) for n in range(M)]
    Nn,d=C.reconstruct_eval(comb,ap,Fr(1,64),p,K,M,m)
    zm=C.md(Fr(1,64),mod); am_z=pow(C.md(Fr(1)-Fr(48,64)+Fr(512,64**2),mod),m,mod)
    Xi=sum(Nn[n]*pow(zm,n,mod) for n in range(d+1))*pow(am_z,-1,mod)%mod
    T1,Y,_=parts(a,b,c,Fr(1,64),1,6,p); L=Lval(-4,p)
    return dict(p=p,chi=chi,consistent=consistent,deg=deg,M=M,etap_mod_p2=etap%(p*p),
                etap_law=(etap//(p*p)-(-chi*L*pow(4,-1,p)))%p==0, Xi_law=(Xi-chi*p*p*T1)%(p**3)==0)
if __name__=='__main__':
    K=int(sys.argv[1])
    for p in map(int,sys.argv[2:]): print(run(p,K),flush=True)
