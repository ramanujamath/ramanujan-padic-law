"""obs:L8cm in sec/digits.tex (2026-12-19). L8 (C-family (12,4,32)) at z=1/64: CM transport of the extension column of L_3 S = x.
With mu = chi(p) p^2 and eta (unique, mod p^4) making xi_r = mu theta^r S - [Phi S(x^p)]_r - eta theta^r F overconvergent for r=0,1,2,
xi_CM = mu^-1 (xi(z) + Phi(z) I_S), I_S = S_z(z^p) the local solution of the inhomogeneous jet equation with S_z(z)=0, Delta = log_p(z^{p-1}).
Prints eta prime = eta/(mu-1) mod p^4, Xcm = (xi_CM)_0 + 6 (xi_CM)_1 mod p^2, T1 mod p^2.  Checks done in obs:L8cm:
  eta prime == chi p^2 (E_{2p-4} - 2 E_{p-3})/8 (mod p^4);  Xcm == T1 + (p/2) chi L(3-p,chi_{-4}) == -(1/2) lambda_2 (mod p^2).
Usage: python3 conjB_L8_extension_cm.py p1 p2 ...  (p > 17; slow)"""
import sys; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import conjB_L8_extension_frobenius as X
import cm_line_cfamily as C
from fractions import Fraction as Fr
import sympy, pickle
from conjB_companion_sums import parts, fq
from conjB_eis_series import Lval
a,b,c=12,4,32; z=Fr(1,64)
def local_transport(U):
    # series in u of Y(z e^u), dY/du = M(x)Y + g(x), Y(0)=0; returns list of coefficient vectors Y_k (k=0..U)
    from math import factorial
    ex=[[Fr(k)**j/factorial(j) for j in range(U+1)] for k in range(3)]  # e^{k u}
    xs=[[z**k*t for t in ex[k]] for k in range(3)]                     # x^k as series in u
    def mul(A,B): return [sum(A[i]*B[j-i] for i in range(j+1)) for j in range(U+1)]
    def inv(A):
        R=[Fr(0)]*(U+1); R[0]=1/A[0]
        for n in range(1,U+1): R[n]=-sum(A[k]*R[n-k] for k in range(1,n+1))*R[0]
        return R
    one=[Fr(1)]+[Fr(0)]*U
    ax=[o-4*a*x1+16*c*x2 for o,x1,x2 in zip(one,xs[1],xs[2])]
    ia=inv(ax)
    m0=mul([2*b*x1-12*c*x2 for x1,x2 in zip(xs[1],xs[2])],ia)
    m1=mul([2*(a+2*b)*x1-44*c*x2 for x1,x2 in zip(xs[1],xs[2])],ia)
    m2=mul([6*a*x1-48*c*x2 for x1,x2 in zip(xs[1],xs[2])],ia)
    g=mul(xs[1],ia)
    Y=[[Fr(0)]*(U+1) for _ in range(3)]
    for n in range(U):
        # coefficient of u^n in RHS
        r0=Y[1][n]; r1=Y[2][n]
        r2=sum(m0[i]*Y[0][n-i]+m1[i]*Y[1][n-i]+m2[i]*Y[2][n-i] for i in range(n+1))+g[n]
        Y[0][n+1]=r0/(n+1); Y[1][n+1]=r1/(n+1); Y[2][n+1]=r2/(n+1)
    return Y
def run(p,K=4,U=14):
    chi=int(sympy.kronecker_symbol(-4,p)); C.P=p; mod=p**K
    m=(K+1)*p; M=2*m+(K+3)*p
    Phi=C.frob_rows(a,b,c,p,M); v=X.seq(1,8,M); s=X.seq(0,1,M)
    th=lambda S:[n*S[n] for n in range(len(S))]
    Sj=[s,th(s),th(th(s))]; Fj=[v,th(v),th(th(v))]
    def atp(S):
        R=[Fr(0)]*M
        for n in range(0,(M-1)//p+1): R[n*p]=S[n]
        return R
    def smul(A,B):
        R=[Fr(0)]*M
        for i,x in enumerate(A):
            if x:
                for k in range(M-i):
                    if B[k]: R[i+k]+=x*B[k]
        return R
    mu=chi*p*p; ap=C.ax_poly(a,c)
    zm=C.md(z,mod); am_z=pow(C.md(Fr(1)-48*z+512*z*z,mod),m,mod)
    def ev(Nn,d): return sum(Nn[n]*pow(zm,n,mod) for n in range(d+1))*pow(am_z,-1,mod)%mod
    xis=[]
    for r in range(3):
        PS=[sum(t) for t in zip(*[smul(Phi[r][q],atp(Sj[q])) for q in range(3)])]
        xis.append([mu*Sj[r][n]-PS[n] for n in range(M)])
    N0,_=C.reconstruct_eval(xis[0],ap,z,p,K,M,m); NF,_=C.reconstruct_eval(v,ap,z,p,K,M,m)
    hi=range(M-2*p,M); n0=next(n for n in hi if NF[n]%p)
    eta=N0[n0]*pow(NF[n0],-1,mod)%mod
    xiz=[];oks=[]
    for r in range(3):
        Nr,_=C.reconstruct_eval(xis[r],ap,z,p,K,M,m); NFr,_=C.reconstruct_eval(Fj[r],ap,z,p,K,M,m)
        R=[(Nr[n]-eta*NFr[n])%mod for n in range(M)]
        oks.append(all(R[n]==0 for n in hi)); d=max([n for n in range(M) if R[n]]+[0])
        xiz.append(ev(R,d))
    Pz=[]
    for r in range(3):
        row=[]
        for q in range(3):
            Nn,d=C.reconstruct_eval(Phi[r][q],ap,z,p,K,M,m); row.append(ev(Nn,d))
        Pz.append(row)
    # Delta = log_p(z^{p-1}) mod p^(K+4)
    R=K+4; mR=p**R; w=(C.md(z,mR)**(p-1)-1)%mR
    Dl=0; wk=1
    for k in range(1,4*R):
        wk=wk*w%mR
        if k%p==0: continue
        Dl=(Dl+(-1)**(k+1)*wk*pow(k,-1,mR))%mR
    # terms with k divisible by p: add exactly via Fractions mod
    from fractions import Fraction
    Dl=Fraction(0)
    wF=Fraction(w)
    for k in range(1,4*R):
        Dl+=Fraction((-1)**(k+1),k)*wF**k
    Dl=C.md(Dl,mR)
    Y=local_transport(U)
    I=[C.md(sum(Y[r][k]*Fraction(Dl)**k for k in range(U+1)),mod) for r in range(3)]
    tot=[(xiz[r]+sum(Pz[r][q]*I[q] for q in range(3)))%mod for r in range(3)]
    assert all(t%(p*p)==0 for t in tot[:2]), ('not divisible', [t%(p*p) for t in tot])
    m2=p**(K-2)
    cm=[(t//(p*p))*chi%m2 for t in tot]
    Xcm=(cm[0]+6*cm[1])%m2
    T1,Yv,_=parts(a,b,c,z,1,6,p)
    etap=eta*pow(mu-1,-1,mod)%mod
    return dict(p=p,chi=chi,oks=oks,etap=etap,Xcm=Xcm,T1=T1%m2,Y=Yv,L=Lval(-4,p),q=fq(2,p))
if __name__=='__main__':
    out=[]
    for p in map(int,sys.argv[1:]):
        r=run(p); out.append(r); print(r,flush=True)
        
