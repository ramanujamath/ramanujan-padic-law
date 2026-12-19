"""Item (i) of rem:eiscmethod: the Eisenstein residue of the C-family (2026-12-19).
For a C-family, build the overconvergent primitive xi of [Jha] Lemma 5.1 from the C-family's own Frobenius matrix Phi
(cm_line_cfamily.frob_rows): theta xi - M xi = f2/a(x) - p^-2 Phi f2/a(x^p), solved as a power series for xi_0 (the free multiple
of the holomorphic solution is fixed by requiring a(x)^m (A+B theta)xi_0-part to be a polynomial mod p, i.e. overconvergence),
then xi_CM = xi(z) + p^-3 Phi(z) I with I = (Delta^3/6, Delta^2/2, Delta)/a(z), Delta = log(z^p/z) ([Jha] Lemma 5.5, "lem:spec").
Test:  (A xi_CM,0 + B xi_CM,1)(z) == -c L(3-p,chi_D)/(2b z)  (mod p),  c the coefficient of obs:eisc  ([Jha] (eq:target) with gamma = 2b).
Output per series: (ratio with the correction I, ratio without it, k = the free constant, degree). Ratio 1 = identity holds.
Usage: python3 scripts/conjB_eisenstein_residue_xi.py L8|1039|17672|L9|Leg32|Leg54 p1 p2 ...   (uses conjB_eis_series.py for the series data)"""
import sys, os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import cm_line_cfamily as C
from fractions import Fraction as Fr
import os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from conjB_eis_series import Lval, cfg
fam=sys.argv[1]; (a,b,c),D,series=cfg[fam]
def run(p):
    M=11*p+10
    C.P=p
    Phi=C.frob_rows(a,b,c,p,M)   # exact Fractions
    def smul(A,B):
        R=[Fr(0)]*M
        for i,x in enumerate(A):
            if x:
                for j in range(M-i): R[i+j]+=x*B[j]
        return R
    ax=[Fr(1),Fr(-4*a),Fr(16*c)]+[Fr(0)]*(M-3)
    axp=[Fr(0)]*M
    for k,cf in enumerate([1,-4*a,16*c]):
        if k*p<M: axp[k*p]=Fr(cf)
    def sinv(A):
        B=[Fr(0)]*M; B[0]=1/A[0]
        for n in range(1,M): B[n]=-sum(A[k]*B[n-k] for k in range(1,n+1) if A[k])*B[0]
        return B
    iaxp=sinv(axp)
    th=lambda S:[n*S[n] for n in range(M)]
    r0=[-x/p**2 for x in smul(Phi[0][2],iaxp)]
    r1=[-x/p**2 for x in smul(Phi[1][2],iaxp)]
    r2=[x for x in smul(sinv(ax),[Fr(1)]+[Fr(0)]*(M-1))]
    t2=[-x/p**2 for x in smul(Phi[2][2],iaxp)]
    r2=[r2[n]+t2[n] for n in range(M)]
    # m_i: a*(m0,m1,m2) polynomials: from L3 = a theta^3 - [2x(2th+1)(a th^2+a th+b) - 4c x^2 (th+1)(2th+1)(2th+3)] lower part
    # a*m2 = 6a x - 48c x^2 ; a*m1 = ... compute generally: L3 = a th^3 - (a m2 th^2 + a m1 th + a m0)
    # 2x(2th+1)(a th^2+a th+b) = 2x(2a th^3 + 3a th^2 + (a+2b) th + b)
    # 4c x^2 (th+1)(2th+1)(2th+3) = 4c x^2 (4 th^3 + 12 th^2 + 11 th + 3)
    am2=[Fr(0),Fr(6*a),Fr(-48*c)]; am1=[Fr(0),Fr(2*(a+2*b)),Fr(-44*c)]; am0=[Fr(0),Fr(2*b),Fr(-12*c)]
    def pmul(poly,S): 
        R=[Fr(0)]*M
        for k,cf in enumerate(poly):
            if cf:
                for n in range(M-k): R[n+k]+=cf*S[n]
        return R
    # RHS = a[th^2 r0 + th r1 + r2] - a m1 r0 - a m2 (th r0 + r1)
    RHS=[x+y+z for x,y,z in zip(pmul([1,-4*a,16*c],th(th(r0))),pmul([1,-4*a,16*c],th(r1)),pmul([1,-4*a,16*c],r2))]
    RHS=[R-u-v for R,u,v in zip(RHS,pmul(am1,r0),pmul(am2,[x+y for x,y in zip(th(r0),r1)]))]
    assert RHS[0]==0, RHS[0]
    X=[Fr(0)]*M
    for n in range(1,M):
        val=RHS[n]+2*(2*n-1)*(a*(n-1)**2+a*(n-1)+b)*X[n-1]
        if n>=2: val-=4*c*(n-1)*(2*n-3)*(2*n-1)*X[n-2]
        X[n]=val/Fr(n**3)
    # F holomorphic
    from math import comb
    u=[Fr(1),Fr(b)]
    for n in range(1,M): u.append(((a*n*n+a*n+b)*u[n]-c*n*n*u[n-1])/((n+1)**2))
    Fs=[Fr(comb(2*n,n))*u[n] for n in range(M)]
    def red(x):
        if x.denominator%p==0: return None
        return x.numerator*pow(x.denominator,-1,p)%p
    out=[]
    for ent in series:
        zs,A,B,cc=ent[:4]; Dser=ent[4] if len(ent)>4 else D
        if Dser%p==0: out.append(None); continue
        Ls=Lval(Dser,p)
        z=Fr(zs)
        if z.denominator%p==0 or (A*B)%p==0: out.append(None); continue
        S0=[A*X[n]+B*(n*X[n]-r0[n]) for n in range(M)]
        S1=[(A+B*n)*Fs[n] for n in range(M)]
        zp=red(z); m=3*p; ap=[1,-4*a,16*c]
        def Nser(S):
            Nn,d=C.reconstruct_eval(S,ap,z,p,1,M,m); return Nn
        N0=Nser(S0); N1=Nser(S1)
        top=range(M-3*p,M)
        k=None; ok=True
        for n in top:
            if k is None:
                if N1[n]%p: k=(-N0[n]*pow(N1[n],-1,p))%p
                elif N0[n]%p: ok=False;break
            elif (N0[n]+k*N1[n])%p: ok=False;break
        if not ok: out.append('notrational'); continue
        Nc=[(N0[n]+(k or 0)*N1[n])%p for n in range(M)]
        dmax=max([n for n in range(M) if Nc[n]]+[0])
        az=(1-4*a*zp+16*c*zp*zp)%p
        iam=pow(pow(az,m,p),-1,p)
        val=sum(Nc[n]*pow(zp,n,p) for n in range(M))*iam%p
        def evr(S):
            Nn=Nser(S); d=max([n for n in range(M) if Nn[n]%p]+[0])
            if d>=M-3*p: return 'nr'
            return sum(Nn[n]*pow(zp,n,p) for n in range(M))*iam%p
        q=((pow(z.numerator,p-1,p*p)*pow(pow(z.denominator,p-1,p*p),-1,p*p)-1)//p)%p
        Ph=[[evr([y/p**j for y in Phi[i][j]]) for j in range(3)] for i in range(2)]
        if any(not isinstance(Ph[i][j],int) for i in range(2) for j in range(3)): out.append(('Phi',Ph)); continue
        inv6=pow(6,-1,p); inv2=pow(2,-1,p)
        corr=sum((A if i==0 else B)*(Ph[i][0]*q**3*inv6+Ph[i][1]*q*q*inv2+Ph[i][2]*q) for i in range(2))*pow(az,-1,p)%p
        val0=val; val=(val+corr)%p
        cl=Fr(cc).numerator*pow(Fr(cc).denominator,-1,p)*Ls%p
        pred=(-cl*pow(2*b*zp,-1,p))%p
        r=val*pow(pred,-1,p)%p if pred else None
        r0_=val0*pow(pred,-1,p)%p if pred else None
        out.append((r if r is None or r<=p//2 else r-p, r0_ if r0_ is None or r0_<=p//2 else r0_-p,'k=%s d=%d'%(k,dmax)))
    print(p,out,flush=True)
import os
EXP=int(os.environ.get('EXP','1'))
for p in [int(x) for x in sys.argv[2:]]: run(p)
