"""Exact check of Lemma lem:gaugeformula as an identity in Q[[w]] up to degree N:
  Phi_C(x(w)) = xi(w) Gt(w) Phi_good(w) T_good(w^p, phi(w)) Gt(phi(w))^{-1},
with Phi computed from the ODE characterization of Lemma lem:frobode.
Usage: python3 scripts/gauge_formula_check.py PAIR p N   (PAIR in 6A, 1039, 17672, L5, L8, L9)"""
import sys, sympy as sp
from fractions import Fraction as F
PAIRS={'6A':('C',(7,2,-8),(17,5,1),[1,-2,1],1),'1039':('C',(10,3,9),(17,5,1),[1,2,1],1),
 '17672':('C',(17,6,72),(17,5,1),[1,-34,1],-1),'L5':('C',(11,3,-1),(11,5,125),[1,-22,125],-1),
 'L8':('C',(12,4,32),(12,4,16),[1,8,16],1),'L9':('C',(9,3,27),(9,3,-27),[1,-18,-27],-1)}
X=sp.symbols('X'); T=sp.symbols('T')
def companion(kind,tr,N):
    a,b,c=tr
    if kind=='C': f=2*(2*T+1)*(a*T**2+a*T+b); g=-4*c*(T+1)*(4*(T+1)**2-1)
    else: f=(2*T+1)*(a*T**2+a*T+b); g=-c*(T+1)**3
    L=sp.Poly(T**3-X*sp.expand(f)-X**2*sp.expand(g),T)
    co=[sp.expand(L.coeff_monomial(T**j)) for j in range(4)]
    lead=co[3]
    ms=[]
    for j in range(3):
        s=sp.series(-co[j]/lead,X,0,N+1).removeO()
        ms.append([F(int(sp.Poly(s,X).coeff_monomial(X**n).p),int(sp.Poly(s,X).coeff_monomial(X**n).q)) for n in range(N+1)])
    Z=[F(0)]*(N+1); one=[F(1)]+[F(0)]*N
    return [[Z,one,Z],[Z,Z,one],ms]
# series helpers (lists of Fractions, length N+1)
def mul(a,b,N):
    r=[F(0)]*(N+1)
    for i,x in enumerate(a):
        if x:
            for j in range(N+1-i): r[i+j]+=x*b[j]
    return r
def add(a,b): return [x+y for x,y in zip(a,b)]
def scal(c,a): return [c*x for x in a]
def th(a): return [n*x for n,x in enumerate(a)]
def inv(a,N):
    r=[F(0)]*(N+1); r[0]=1/a[0]
    for n in range(1,N+1): r[n]=-sum(a[k]*r[n-k] for k in range(1,n+1))/a[0]
    return r
def comp(a,u,N):  # a(u(w)), u(0)=0
    r=[F(0)]*(N+1); pw=[F(1)]+[F(0)]*N
    for k in range(N+1):
        if a[k]: r=add(r,scal(a[k],pw))
        pw=mul(pw,u,N)
    return r
def mmul(A,B,N): return [[ [sum(x) for x in zip(*[mul(A[i][k],B[k][j],N) for k in range(3)])] for j in range(3)] for i in range(3)]
def madd(A,B): return [[add(A[i][j],B[i][j]) for j in range(3)] for i in range(3)]
def mscal(c,A): return [[scal(c,A[i][j]) for j in range(3)] for i in range(3)]
def mcomp(A,u,N): return [[comp(A[i][j],u,N) for j in range(3)] for i in range(3)]
def mth(A): return [[th(A[i][j]) for j in range(3)] for i in range(3)]
def frob(M,p,N):
    Mp=[[ [M[i][j][n//p] if n%p==0 else F(0) for n in range(N+1)] for j in range(3)] for i in range(3)]
    Psi=[[[F(0)]*(N+1) for j in range(3)] for i in range(3)]
    for i in range(3): Psi[i][i][0]=F(p**i)
    Nm=sp.Matrix([[0,1,0],[0,0,1],[0,0,0]])
    for n in range(1,N+1):
        # rhs_n = sum_{k>=1} M_k Psi_{n-k} - p Psi_{n-k} Mp_k
        R=sp.zeros(3,3)
        for i in range(3):
            for j in range(3):
                s=F(0)
                for k in range(1,n+1):
                    for l in range(3):
                        s+=M[i][l][k]*Psi[l][j][n-k]-p*Psi[i][l][n-k]*Mp[l][j][k]
                R[i,j]=sp.Rational(s.numerator,s.denominator)
        # solve n Y - N Y + p Y N = R
        Y=sp.Matrix(3,3,sp.symbols('y0:9'))
        sol=sp.solve(list(n*Y-Nm*Y+p*Y*Nm-R),list(Y))
        for i in range(3):
            for j in range(3):
                v=sp.Rational(sol[Y[i,j]]); Psi[i][j][n]=F(int(v.p),int(v.q))
    return Psi
def run(name,p,Nout):
    N=Nout+p  # phi/w^p is only known to degree N-p
    kind,trC,trG,Qc,s=PAIRS[name]
    MC=companion('C',trC,N); MG=companion('G',trG,N)
    PhiC=frob(MC,p,N); PhiG=frob(MG,p,N)
    Q=[F(c) for c in Qc]+[F(0)]*(N+1-len(Qc))
    xw=scal(F(s),[F(0)]+mul([F(1)]+[F(0)]*N,inv(Q,N),N)[:N])     # x(w)=s w/Q
    LHS=mcomp(PhiC,xw,N)
    # phi = x^{-1}(x(w)^p): invert x(w) as series
    xinv=[F(0),F(s)]+[F(0)]*(N-1)
    for it in range(N):
        e=add(comp(xw,xinv,N),scal(-1,[F(0),F(1)]+[F(0)]*(N-1)))
        xinv=add(xinv,scal(F(-s),e))
    xp=[F(1)]+[F(0)]*N
    for _ in range(p): xp=mul(xp,xw,N)
    phi=comp(xinv,xp,N)
    assert all(phi[n]==0 for n in range(p)) and phi[p]==1
    # sqrt series
    def sqrt1(a):
        r=[F(0)]*(N+1); r[0]=F(1)
        for n in range(1,N+1): r[n]=(a[n]-sum(r[k]*r[n-k] for k in range(1,n)))/2
        return r
    S=sqrt1(Q); xi=mul(S,inv(comp(S,phi,N),N),N)
    Qd=[n*Q[n] for n in range(N+1)]; QmwQ=add(Q,scal(-1,Qd))
    h=mul(Q,inv(QmwQ,N),N); ell=mul(scal(F(1,2),th(Q)),inv(Q,N),N)
    hl=mul(h,ell,N)
    Z=[F(0)]*(N+1); one=[F(1)]+Z[1:]
    Gt=[[one,Z,Z],[hl,h,Z],[add(mul(h,th(hl),N),mul(hl,hl,N)), mul(h,add(scal(2,hl),th(h)),N), mul(h,h,N)]]
    # T = (sum eps^k/k! M_k(w^p))^{-1}, eps=log(phi/w^p)
    u=[phi[n+p] if n+p<=N else F(0) for n in range(N+1)]  # phi/w^p
    um1=add(u,scal(-1,one)); eps=Z[:]; pw=one[:]
    for k in range(1,N+1):
        pw=mul(pw,um1,N); eps=add(eps,scal(F((-1)**(k+1),k),pw))
    Mw=[[ [MG[i][j][n//p] if n%p==0 else F(0) for n in range(N+1)] for j in range(3)] for i in range(3)]
    Mk=[[one if i==j else Z for j in range(3)] for i in range(3)]; E=Mk; ek=one; fact=1
    # M_{k+1}(t) = theta_t M_k + M_k M at t=w^p; theta_t = (1/p) theta_w on functions of w^p
    for k in range(1,N+1):
        Mk=madd(mscal(F(1,p),mth(Mk)),mmul(Mk,Mw,N)); ek=mul(ek,eps,N); fact*=k
        E=madd(E,[[mul(scal(F(1,fact),ek),Mk[i][j],N) for j in range(3)] for i in range(3)])
    Em=sp.Matrix(3,3,lambda i,j:0)
    # invert E via series: E = I + X, inverse by Neumann on X (X has w-valuation>=1)
    Xm=madd(E,mscal(F(-1),[[one if i==j else Z for j in range(3)] for i in range(3)]))
    Tm=[[one if i==j else Z for j in range(3)] for i in range(3)]; Pk=Tm
    for k in range(1,N+1):
        Pk=mscal(F(-1),mmul(Pk,Xm,N)); Tm=madd(Tm,Pk)
    Gtphi=mcomp(Gt,phi,N)
    # inverse of lower triangular Gtphi
    d1=inv(Gtphi[1][1],N); d2=inv(Gtphi[2][2],N)
    i10=scal(-1,mul(Gtphi[1][0],d1,N)); i21=scal(-1,mul(Gtphi[2][1],mul(d1,d2,N),N))
    i20=mul(add(scal(-1,Gtphi[2][0]),scal(-1,mul(Gtphi[2][1],i10,N))),d2,N)
    Ginv=[[one,Z,Z],[i10,d1,Z],[i20,i21,d2]]
    RHS=mmul(mmul(mmul(Gt,PhiG,N),Tm,N),Ginv,N)
    RHS=[[mul(xi,RHS[i][j],N) for j in range(3)] for i in range(3)]
    bad=[(i,j,n) for i in range(3) for j in range(3) for n in range(Nout+1) if LHS[i][j][n]!=RHS[i][j][n]]
    print(name,'p',p,'N',Nout,'mismatches',len(bad), bad[:5])
if __name__=='__main__':
    run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
