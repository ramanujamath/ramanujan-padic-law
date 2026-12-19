"""Split of S_p's p^3 term into the Eisenstein residue and an anomaly (2026-12-19).
For a C-family series sum (A+Bn) v_n z^n, with Phi the Frobenius matrix (cm_line_cfamily.frob_rows), xi the overconvergent
solution of theta xi - M xi = f2/a(x) - p^-2 Phi f2/a(x^p) ([Jha] Lemma 5.1), Res = (A xi_CM,0 + B xi_CM,1)(z) mod p, computes mod p^4:
  Sp, lam = chi(p) p, Res, Vxi = ((A+B theta) xi_0)(z) mod p, VD = ((A+B theta)D00)(z), D00 = Phi00 - G0, and
  Anom = Sp - lam A + 2bz p^3 Res, E1 = -VD + 2bz p^3 Vxi, F12 = 12 c z^2 p^3 (Res - Vxi).
The identity Anom == E1 + F12 (mod p^4) is lem:anomsplit (algebra from prop:passage); printed as a check.
Also checks the defect shape (E) of rem:natshape: Phi00 - G0 - a(x^p)m0(x^p) p^3 xi_0 is x^p(beta G1 + v_{p-1} Sigma1) mod p^4.
Usage: python3 conjB_anomaly_split.py a b c z A B D p1 p2 ..."""
import sys, os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import cm_line_cfamily as C, h1_frobenius as H
from fractions import Fraction as Fr
from math import comb
import sympy
def run(a,b,c,z,A,B,p,D=None,quiet=False):
    K=4; mod=p**K; C.P=p
    m=(K+1)*p; M=2*m+(K+3)*p
    Phi=C.frob_rows(a,b,c,p,M)
    ap=C.ax_poly(a,c); zm=C.md(z,mod)
    am_z=pow(C.md(1-4*a*z+16*c*z*z,mod),m,mod)
    def ev(S,KK=K):
        md_=p**KK
        Nn,d=C.reconstruct_eval(S,ap,z,p,KK,M,m); assert d<M-p, ('not overconvergent',d)
        return sum(Nn[n]*pow(zm,n,md_) for n in range(d+1))*pow(am_z,-1,md_)%md_
    # --- passage pieces mod p^4
    rp=H.r_coeffs(a,b,c,p,3,scale=p)
    G0=[rp[n][0] if n<p else Fr(0) for n in range(M)]
    D00=[Phi[0][0][n]-G0[n] for n in range(M)]
    VD=ev([(A+B*n)*D00[n] for n in range(M)])
    Pz=[[ev(Phi[r][s]) for s in range(3)] for r in range(3)]
    cc=[(A*Pz[0][s]+B*Pz[1][s])%mod for s in range(3)]
    v=H.r_coeffs(a,b,c,p,1); Sp=C.md(sum((A+B*n)*v[n][0]*z**n for n in range(p)),mod)
    q=C.md((z**(p-1)-1)/p,p)
    # --- xi_0 as a power series (exact), as in conjB_eisenstein_residue_xi.py
    def smul(X,Y):
        R=[Fr(0)]*M
        for i,x in enumerate(X):
            if x:
                for j in range(M-i): R[i+j]+=x*Y[j]
        return R
    def sinv(X):
        Y=[Fr(0)]*M; Y[0]=1/X[0]
        for n in range(1,M): Y[n]=-sum(X[k]*Y[n-k] for k in range(1,n+1) if X[k])*Y[0]
        return Y
    ax=[Fr(1),Fr(-4*a),Fr(16*c)]+[Fr(0)]*(M-3)
    axp=[Fr(0)]*M
    for k,cf in enumerate([1,-4*a,16*c]):
        if k*p<M: axp[k*p]=Fr(cf)
    iaxp=sinv(axp)
    th=lambda S:[n*S[n] for n in range(M)]
    r0=[-x/p**2 for x in smul(Phi[0][2],iaxp)]
    r1=[-x/p**2 for x in smul(Phi[1][2],iaxp)]
    r2=sinv(ax)
    t2=[-x/p**2 for x in smul(Phi[2][2],iaxp)]
    r2=[r2[n]+t2[n] for n in range(M)]
    am2=[Fr(0),Fr(6*a),Fr(-48*c)]; am1=[Fr(0),Fr(2*(a+2*b)),Fr(-44*c)]
    def pmul(poly,S):
        R=[Fr(0)]*M
        for k,cf in enumerate(poly):
            if cf:
                for n in range(M-k): R[n+k]+=cf*S[n]
        return R
    RHS=[x+y+w for x,y,w in zip(pmul([1,-4*a,16*c],th(th(r0))),pmul([1,-4*a,16*c],th(r1)),pmul([1,-4*a,16*c],r2))]
    RHS=[R-u-w for R,u,w in zip(RHS,pmul(am1,r0),pmul(am2,[x+y for x,y in zip(th(r0),r1)]))]
    assert RHS[0]==0
    X=[Fr(0)]*M
    for n in range(1,M):
        val=RHS[n]+2*(2*n-1)*(a*(n-1)**2+a*(n-1)+b)*X[n-1]
        if n>=2: val-=4*c*(n-1)*(2*n-3)*(2*n-1)*X[n-2]
        X[n]=val/Fr(n**3)
    u=[Fr(1),Fr(b)]
    for n in range(1,M): u.append(((a*n*n+a*n+b)*u[n]-c*n*n*u[n-1])/((n+1)**2))
    Fs=[Fr(comb(2*n,n))*u[n] for n in range(M)]
    # free multiple k of F fixed by overconvergence (mod p) of (A+B theta)xi_0 + B * (p^-2 Phi02/a(x^p)) = A xi0 + B xi1
    S0=[A*X[n]+B*(n*X[n]-r0[n]) for n in range(M)]
    S1=[(A+B*n)*Fs[n] for n in range(M)]
    mm=int(os.environ.get("MM","3"))*p
    def Nser(S): return C.reconstruct_eval(S,ap,z,p,1,M,mm)[0]
    N0=Nser(S0); N1=Nser(S1); kk=None
    for n in range(M-3*p,M):
        if N1[n]%p: kk=(-N0[n]*pow(N1[n],-1,p))%p; break
    assert kk is not None
    for n in range(M-3*p,M): assert (N0[n]+kk*N1[n])%p==0, 'not rational'
    iam=pow(pow(C.md(1-4*a*z+16*c*z*z,p),mm,p),-1,p)
    zp_=zm%p
    def ev1c(pairs):
        Nn=[0]*M
        for coef,S in pairs:
            NS=Nser(S); Nn=[(x+coef*y)%p for x,y in zip(Nn,NS)]
        d=max([n for n in range(M) if Nn[n]%p]+[0]); assert d<M-3*p, (d,M)
        return sum(Nn[n]*pow(zp_,n,p) for n in range(M))*iam%p
    xi01=ev1c([(1,S0),(kk,S1)])                                           # (A xi_0 + B xi_1)(z)
    Vxi=ev1c([(1,S0),(kk,S1),(B,r0)])                                     # ((A+B th)xi_0)(z)
    az=C.md(1-4*a*z+16*c*z*z,p)
    corr=( (cc[1]//p)*q*q*pow(2,-1,p) + (cc[2]//(p*p))*q + (cc[0]%p)*0 )*pow(az,-1,p)%p   # p^-3 b0 Phi(z) I mod p
    Res=(xi01+corr)%p
    chi=int(sympy.jacobi_symbol(D%p,p)) if D is not None else None
    lam=None
    # lambda from the passage formula
    m0=lambda x:(2*b*x-12*c*x*x)/(1-4*a*x+16*c*x*x)
    for L in (p,-p):
        rhs=(L*A-VD-p*B*C.md(m0(z**p),mod)*Pz[0][2]-p**3*C.md(m0(z),mod)*((q*q*pow(2,-1,p)*(cc[1]//p)+q*(cc[2]//(p*p)))%p))%mod
        if (rhs-Sp)%mod==0: lam=L
    zz=C.md(z,mod)
    Anom=(Sp-lam*A+2*b*zz*p**3*Res)%mod
    E1=(-VD+2*b*zz*p**3*Vxi)%mod
    F12=(12*c*zz*zz*p**3*(Res-Vxi))%mod
    xi0=[(C.md(X[n],p)+kk*C.md(Fs[n],p))%p for n in range(M)]
    E=[C.md(D00[n],mod) for n in range(M)]
    for n in range(M):
        if n>=p: E[n]=(E[n]-2*b*p**3*xi0[n-p])%mod
        if n>=2*p: E[n]=(E[n]+12*c*p**3*xi0[n-2*p])%mod
    return dict(Eser=E,M=M,p=p,lam=lam,Sp=Sp,Res=Res,Vxi=Vxi,VD=VD,Anom=Anom,E1=E1,F12=F12,check=(Anom-E1-F12)%mod,q=q,cc=cc,Pz=Pz,k=kk)
def seqs(a,b,c,w,N,init):
    """r_k(w) (init=(0,1)) or the companion varsigma_k(w) (init=(1,0)) for k<N: (k+w)^3 y_k = 2(2k+2w-1)(a(k+w-1)^2+a(k+w-1)+b) y_{k-1} - 4c(k+w-1)(2k+2w-3)(2k+2w-1) y_{k-2}."""
    prev2,prev=init; out=[prev]
    for n in range(1,N):
        x=Fr(n)+w
        val=(2*(2*x-1)*(a*(x-1)**2+a*(x-1)+b)*prev-4*c*(x-1)*(2*x-3)*(2*x-1)*prev2)/x**3
        out.append(val); prev2,prev=prev,val
    return out
def check_E(a,b,c,z,A,B,p,D):
    """(E): D00 - a(x^p)m0(x^p) p^3 xi_0 == x^p (beta G1(x) + v_{p-1} Sigma1(x)) mod p^4, with G1 = sum_{k<p} r_k(p) x^k,
    Sigma1 = sum_{k<p} varsigma_k(p) x^k; returns (support ok, form ok, beta-(v_p-v_1) digits, delta-v_{p-1} mod p^3)."""
    r=run(a,b,c,z,A,B,p,D); E=r['Eser']; M=r['M']; mod=p**4
    supp=all(E[n]==0 for n in range(M) if not (p<=n<2*p))
    md=lambda x,m:x.numerator*pow(x.denominator,-1,m)%m
    R=seqs(a,b,c,Fr(p),p,(Fr(0),Fr(1))); S=seqs(a,b,c,Fr(p),p,(Fr(1),Fr(0))); V=seqs(a,b,c,Fr(0),p+1,(Fr(0),Fr(1)))
    e=[E[p+k] for k in range(p)]
    beta=e[0]*pow(md(R[0],mod),-1,mod)%mod
    u=S[1]/p; num=(e[1]-beta*md(R[1],mod))%mod
    delta=(num//p)*md(1/u,p**3)%p**3
    form=all((e[k]-beta*md(R[k],mod)-delta*md(S[k]/p,p**3)*p)%mod==0 for k in range(p))
    return supp,form,((beta-md(V[p]-V[1],mod))%mod)//p**3,(delta-md(V[p-1],p**3))%p**3
if __name__=='__main__':
    # usage: a b c z A B D p1 p2 ...   prints the split and the check of (E)
    a,b,c=map(int,sys.argv[1:4]); z=Fr(sys.argv[4]); A,B,D=int(sys.argv[5]),int(sys.argv[6]),int(sys.argv[7])
    for p in map(int,sys.argv[8:]):
        r=run(a,b,c,z,A,B,p,D)
        dig=lambda x:[(x//p**i)%p for i in range(4)]
        print(p,'lam',r['lam'],'split-check',r['check'],'Anom',dig(r['Anom']),'Res',r['Res'],'Vxi',r['Vxi'],flush=True)
        print('   (E): support in [p,2p) %s, form %s, (beta-(v_p-v_1))/p^3 = %s, delta - v_{p-1} = %s'%check_E(a,b,c,z,A,B,p,D),flush=True)
