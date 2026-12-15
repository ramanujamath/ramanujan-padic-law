"""Test the CM-line eigen-equation b0 Phi(z) T(z^p,z) = lambda b0 (mod p^4) for a C-family series.
Phi = U(x) Delta U(x^p)^{-1} (h1_frobenius), reconstructed as N(x)/a(x)^m mod p^K, evaluated at z.
T(z^p,z): transport of solutions of theta y = M y from z to z^p."""
import sys, os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import h1_frobenius as H
from anomalous_catalogue import SERIES
import math

def md(x,M):
    x=Fr(x); assert x.denominator % P != 0, ('non-integral', x)
    return x.numerator*pow(x.denominator,-1,M)%M

def frob_rows(a,b,c,p,M):
    K=3
    r=H.r_coeffs(a,b,c,M,K)
    F=[[r[n][i] for n in range(M)] for i in range(K)]
    th=lambda S:[n*S[n] for n in range(len(S))]
    Z=[Fr(0)]*M
    Fi=lambda i:F[i] if i>=0 else Z
    U=[[None]*3 for _ in range(3)]
    for j in range(3):
        U[0][j]=Fi(j)
        U[1][j]=[th(Fi(j))[n]+Fi(j-1)[n] for n in range(M)]
        U[2][j]=[th(th(Fi(j)))[n]+2*th(Fi(j-1))[n]+Fi(j-2)[n] for n in range(M)]
    My=(M-1)//p+1
    # inverse of U(y) as power series in y, length My
    def smul(A,B,L): 
        C=[Fr(0)]*L
        for i,x in enumerate(A[:L]):
            if x:
                for j in range(L-i): C[i+j]+=x*B[j]
        return C
    Uy=[[U[i][j][:My] for j in range(3)] for i in range(3)]
    I=[[[Fr(int(i==j and n==0)) for n in range(My)] for j in range(3)] for i in range(3)]
    N=[[[Uy[i][j][n]-I[i][j][n] for n in range(My)] for j in range(3)] for i in range(3)]
    def mm(X,Y,L): return [[[sum(v) for v in zip(*[smul(X[i][k],Y[k][j],L) for k in range(3)])] for j in range(3)] for i in range(3)]
    inv=I; term=I
    for k in range(1,My+1):
        term=mm(term,[[[-x for x in N[i][j]] for j in range(3)] for i in range(3)],My)
        inv=[[[inv[i][j][n]+term[i][j][n] for n in range(My)] for j in range(3)] for i in range(3)]
    Delta=[1,p,p*p]
    Phi=[[[Fr(0)]*M for j in range(3)] for i in range(3)]
    for i in range(3):
        for j in range(3):
            for k in range(3):
                A=U[i][k]; B=inv[k][j]; d=Delta[k]
                for m,y in enumerate(B):
                    if y==0: continue
                    s=m*p
                    for n in range(M-s): Phi[i][j][n+s]+=d*y*A[n]
    return Phi

def ax_poly(a,c): return [1,-4*a,16*c]

def reconstruct_eval(S,apoly,z,p,K,M,m):
    """S power series (Fractions, p-integral) ~ N/a^m; return (N/a^m)(z) mod p^K and check."""
    mod=p**K
    s=[md(x,mod) for x in S]
    am=[1]
    for _ in range(m):
        am=[ (sum(am[i]*apoly[j-i] for i in range(max(0,j-2),min(j,len(am)-1)+1)))%mod for j in range(len(am)+2)]
    Nn=[sum(s[i]*am[n-i] for i in range(max(0,n-len(am)+1),n+1))%mod for n in range(M)]
    # find degree
    d=max([n for n in range(M) if Nn[n]%mod]+[0])
    return Nn, d

if False:
    i=int(sys.argv[1]); p=int(sys.argv[2]); K=int(sys.argv[3]) if len(sys.argv)>3 else 4
    P=p
    fam,z,A,B,D=SERIES[i]
    print(fam,z,A,B,D)
    a,b,c=tuple(int(t) for t in __import__('re').findall(r'\(([-0-9,]+)\)',fam)[-1].split(','))
    m=(K+1)*p; M=2*m+ (K+3)*p
    Phi=frob_rows(a,b,c,p,M)
    ap=ax_poly(a,c)
    for mm_ in (m,):
        Nn,d=reconstruct_eval(Phi[0][0],ap,z,p,K,M,mm_)
        print('m',mm_,'M',M,'deg N_00',d)

def Mmat_series(a,b,c,z,L):
    """M(z+u) as power series in u (Fractions), L terms. theta^3 F = (x g' - x^2 h')/a(x) with g,h minus leading."""
    import sympy as sp
    th,x=sp.symbols('th x')
    g=sp.expand(2*(2*th+1)*(a*th**2+a*th+b)); h=sp.expand(4*c*(th+1)*(4*(th+1)**2-1))
    gp=[g.coeff(th,k) for k in range(3)]; hp=[h.coeff(th,k) for k in range(3)]
    u=sp.symbols('u'); X=sp.Rational(z.numerator,z.denominator)+u
    aX=1-4*a*X+16*c*X**2
    rows=[]
    for k in range(3):
        f=sp.series((X*gp[k]-X**2*hp[k])/aX,u,0,L).removeO()
        rows.append([Fr(str(sp.Rational(f.coeff(u,n)))) for n in range(L)])
    return rows  # third-row entries m0,m1,m2 as series in u

def transport(a,b,c,z,p,L=40):
    m=Mmat_series(a,b,c,z,L)
    def Mk(k):
        R=[[Fr(0)]*3 for _ in range(3)]
        if k==0: R[0][1]=Fr(1); R[1][2]=Fr(1)
        for j in range(3): R[2][j]=m[j][k]
        return R
    def mul(X,Y): return [[sum(X[i][l]*Y[l][j] for l in range(3)) for j in range(3)] for i in range(3)]
    Ys=[[[Fr(int(i==j)) for j in range(3)] for i in range(3)]]
    Ms=[Mk(k) for k in range(L)]
    for n in range(L-1):
        S=[[Fr(0)]*3 for _ in range(3)]
        for k in range(n+1):
            Pm=mul(Ms[k],Ys[n-k])
            S=[[S[i][j]+Pm[i][j] for j in range(3)] for i in range(3)]
        Ys.append([[ (S[i][j]-n*Ys[n][i][j])/(z*(n+1)) for j in range(3)] for i in range(3)])
    h=z**p-z
    T=[[sum(Ys[n][i][j]*h**n for n in range(L)) for j in range(3)] for i in range(3)]
    return T

def main2(i,p,K):
    global P
    P=p
    fam,z,A,B,D=SERIES[i]
    a,b,c=tuple(int(t) for t in __import__('re').findall(r'\(([-0-9,]+)\)',fam)[-1].split(','))
    m=(K+1)*p; M=2*m+(K+3)*p
    Phi=frob_rows(a,b,c,p,M)
    ap=ax_poly(a,c); mod=p**K
    am_z=pow(md(1-4*a*z+16*c*z*z,mod),m,mod)
    Pz=[[0]*3 for _ in range(3)]
    for r in range(3):
        for s in range(3):
            Nn,d=reconstruct_eval(Phi[r][s],ap,z,p,K,M,m)
            assert d< M-p, (r,s,d)
            zm=md(z,mod)
            val=sum(Nn[n]*pow(zm,n,mod) for n in range(d+1))%mod
            Pz[r][s]=val*pow(am_z,-1,mod)%mod
    T=transport(a,b,c,z,p)
    Tm=[[md(T[r][s],mod) for s in range(3)] for r in range(3)]
    b0=[A%mod,B%mod,0]
    v=[sum(b0[r]*Pz[r][s] for r in range(3))%mod for s in range(3)]
    w=[sum(v[r]*Tm[r][s] for r in range(3))%mod for s in range(3)]
    lam=w[0]*pow(A,-1,mod)%mod
    res=[(w[s]-lam*b0[s])%mod for s in range(3)]
    lc=lam if lam<mod//2 else lam-mod
    # S_p
    v_=H.r_coeffs(a,b,c,p,1)  # r_n(0) = v_n
    Sp=sum((A+B*n)*v_[n][0]*z**n for n in range(p))
    print(fam,z,'p',p,'lambda=',lc,'(p=',p,') residual',res,' S_p - lambda A mod p^K:', (md(Sp,mod)-lam*A)%mod, 'v_p(S_p-lam A)=', H.vp(Sp-lc*A,p) if True else '')
if __name__=='__main__':
    main2(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else 4)
