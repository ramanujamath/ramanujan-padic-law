"""(E) from a deformed Lucas congruence (prop:EfromDL, thm:DL6A, cor:Efinite).
For a C-family (a,b,c) and a prime p, r_n(v) is the deformation of the recurrence n^3 v_n = 2(2n-1)(a m^2+a m+b) v_{n-1}
- 4c m(4m^2-1) v_{n-2} (m=n-1), as exact power series modulo v^4.
 (DL_p): there are h in p^3 Z_p and a cubic alpha in p^2 Z_p[w] with [w^3]alpha in p^3 Z_p such that for 1<=m<=M_p=min(p-1,12)
      (1+h v^3) r_{mp}(pv) == (1+h(m+v)^3) r_m(v) + alpha(m-1+v) r_{m-1}(v)   mod (p^4, v^4).
   h is solved from one coefficient at m=2, alpha is the case m=1; the script checks every m and prints h/(p^3 B_{p-3}) mod p.
 (Id_p): Psi(y)=(2by-12cy^2) a(y)^3 G_0(y) has a coefficient Psi_j != 0 mod p with 10<=j<=M_p.
 --jet   also computes the first row of the jet Frobenius matrix from (*) of prop:EfromDL in degrees < (M+1)p and checks that it
         vanishes mod p^4 in degrees >= 2p, and that Phi_00 = Lambda_0 + m_0(x^p) Lambda_3 exactly.
 --6a    checks the closed form of thm:DL6A and the identities of lem:interp6A4.
Usage: python3 conjB_E_deformed_lucas.py [--jet] [--6a] FAMILY p1 p2 ...   (FAMILY in 6A,(10,3,9),L5,L8,L9,(17,6,72),Leg32,Leg54,all)"""
import sys
from fractions import Fraction as Fr
from math import comb
from sympy import bernoulli
K=4
FAM={'6A':(7,2,-8),'(10,3,9)':(10,3,9),'L5':(11,3,-1),'L8':(12,4,32),'L9':(9,3,27),'(17,6,72)':(17,6,72),
     'Leg32':(32,12,256),'Leg54':(54,21,729)}
def mul(P,Q):
    R=[Fr(0)]*K
    for i in range(K):
        if P[i]:
            for j in range(K-i): R[i+j]+=P[i]*Q[j]
    return R
def inv(P):
    R=[Fr(0)]*K; R[0]=1/P[0]
    for k in range(1,K): R[k]=-sum(P[i]*R[k-i] for i in range(1,k+1))/P[0]
    return R
def lin(c0,c1): P=[Fr(0)]*K; P[0]=Fr(c0); P[1]=Fr(c1); return P
def seq(a,b,c,N,s):
    """r_n(s v) mod v^4, n<N"""
    r=[lin(1,0)]; z=[Fr(0)]*K; prev2=z; prev=r[0]
    for n in range(1,N):
        x=lin(n,s); x1=lin(n-1,s)
        q=[a*t for t in mul(x1,x1)]; q=[q[i]+a*x1[i] for i in range(K)]; q[0]+=b
        al=mul([2*t for t in lin(2*n-1,2*s)],q)
        be=[4*c*t for t in mul(mul(x1,lin(2*n-3,2*s)),lin(2*n-1,2*s))]
        val=mul([u-w for u,w in zip(mul(al,prev),mul(be,prev2))],inv(mul(mul(x,x),x)))
        r.append(val); prev2,prev=prev,val
    return r
def vp(x,p):
    if x==0: return 99
    n,d=x.numerator,x.denominator; e=0
    while n%p==0: n//=p; e+=1
    while d%p==0: d//=p; e-=1
    return e
def md(x,p): return x.numerator*pow(x.denominator,-1,p)%p
def shift(P,h):
    R=[Fr(0)]*K
    for i in range(K):
        for j in range(i+1): R[j]+=P[i]*comb(i,j)*Fr(h)**(i-j)
    return R
def cubic(m,h):  # coefficients in v of 1+h(m+v)^3
    C=shift([Fr(0)]*3+[Fr(1)],m); return [(1 if i==0 else 0)+h*t for i,t in enumerate(C)]
def Bp3(p): b=bernoulli(p-3); return Fr(int(b.p),int(b.q))
def check(a,b,c,p,M,jet=False):
    rp=seq(a,b,c,(M+1)*p+1,p); r=seq(a,b,c,M+2,1)
    def resid(m,h):
        g=[Fr(1),Fr(0),Fr(0),h]
        al=[x-y for x,y in zip(mul(rp[p],g),mul(cubic(1,h),r[1]))]
        return [x-y-z for x,y,z in zip(mul(rp[m*p],g),mul(cubic(m,h),r[m]),mul(shift(al,m-1),r[m-1]))],al
    R0,_=resid(2,0); R1=[x-y for x,y in zip(resid(2,1)[0],R0)]
    i=min(range(K),key=lambda i: vp(R1[i],p)); h=-R0[i]/R1[i]
    worst=min(min(vp(x,p) for x in resid(m,h)[0]) for m in range(1,M+1))
    al=resid(1,h)[1]
    alok=min(vp(x,p) for x in al)>=2 and vp(al[3],p)>=3
    dl=vp(h,p)>=3 and worst>=4 and alok
    G0=[md(rp[n][0],p) for n in range(p)]
    def pm(P,Q):
        R_=[0]*(len(P)+len(Q)-1)
        for i_,x in enumerate(P):
            for j_,y in enumerate(Q): R_[i_+j_]=(R_[i_+j_]+x*y)%p
        return R_
    ay=[1,(-4*a)%p,(16*c)%p]; Psi=pm(pm(pm(pm([0,(2*b)%p,(-12*c)%p],ay),ay),ay),G0)
    idok=any(Psi[j]%p for j in range(10,min(M,len(Psi)-1)+1))
    kappa=md(h/p**3/Bp3(p),p) if vp(Bp3(p),p)==0 else None
    out=dict(DL=dl,Id=idok,vp_h=vp(h,p),min_vp_resid=worst,h_over_p3B=kappa)
    if jet: out.update(jetrow(a,b,c,p,M,rp,r,h))
    return out
def jetrow(a,b,c,p,M,rp,r,h):
    NN=(M+1)*p; g=[Fr(1),Fr(0),Fr(0),h]
    def pw(i,j):
        P=[Fr(1)]+[Fr(0)]*(K-1)
        for _ in range(j): P=mul(P,lin(i,1))
        return P
    Lam=[None]*NN; Phi=[None]*NN
    for N in range(NN):
        rhs=mul(g,rp[N]); rhs3=list(rp[N][:3])
        for i in range(1,N//p+1):
            s=[Fr(0)]*K; s3=[Fr(0)]*3
            for j in range(4): s=[x+Lam[N-i*p][j]*y for x,y in zip(s,pw(i,j))]
            for j in range(3): s3=[x+Phi[N-i*p][j]*y for x,y in zip(s3,pw(i,j)[:3])]
            rhs=[x-y for x,y in zip(rhs,mul(r[i],s))]
            t3=[sum(r[i][u]*s3[d-u] for u in range(d+1)) for d in range(3)]
            rhs3=[x-y for x,y in zip(rhs3,t3)]
        Lam[N]=rhs; Phi[N]=rhs3
    nz=sum(1 for N in range(2*p,NN) for j in range(4) if vp(Lam[N][j],p)<4)
    ia=[Fr(1)]
    for k in range(1,NN//p+2): ia.append(4*a*ia[k-1]-16*c*(ia[k-2] if k>=2 else 0))
    m0=[2*b*(ia[k-1] if k>=1 else 0)-12*c*(ia[k-2] if k>=2 else 0) for k in range(NN//p+2)]
    diff=max((Phi[N][0]-Lam[N][0]-sum(m0[k]*Lam[N-k*p][3] for k in range(N//p+1)))!=0 for N in range(NN))
    return dict(jet_row_nonzero_in_deg_ge_2p=nz,Phi00_frame_identity=not diff)
def check6a(p):
    a,b,c=FAM['6A']; M=min(p-1,12); rp=seq(a,b,c,M*p+1,p); r=seq(a,b,c,M+2,1); B=Bp3(p); worst=99
    for m in range(1,M+1):
        N=lin(m,1); N2=mul(N,N); N3=mul(N2,N)
        f=[(1 if i==0 else 0)-p**3*B*(N3[i]-(1 if i==3 else 0)) for i in range(K)]
        al=[Fr(7,3)*p**3*B*t for t in mul(N2,lin(2*m-1,2))]
        worst=min(worst,min(vp(x-y-z,p) for x,y,z in zip(rp[m*p],mul(f,r[m]),mul(al,r[m-1]))))
    return worst
def Gam(n,cc):
    P=[Fr(1)]+[Fr(0)]*(K-1)
    for i in range(1,n+1): P=mul(P,lin(i,cc))
    return P
def lemma6a(Nmax=8):
    """lem:interp6A4 (1),(2) exactly modulo v^4 for n,m<=Nmax"""
    def C(n,k,lam): return mul(Gam(n,1),inv(mul(Gam(k,lam),Gam(n-k,1-lam))))
    def T(n,lam):
        S=[Fr(0)]*K
        for k in range(n+1): cc=C(n,k,lam); S=[x+y for x,y in zip(S,mul(mul(cc,cc),cc))]
        return S
    def U(n,lam):
        S=[Fr(0)]*K
        for k in range(n+1):
            cc=C(n,k,lam); S=[x+y for x,y in zip(S,mul(mul(mul(cc,cc),cc),mul(lin(k,lam),lin(n-k,1-lam))))]
        return S
    a,b,c=FAM['6A']; r=seq(a,b,c,Nmax+1,1)
    beta=lambda n: mul(Gam(2*n,2),inv(mul(Gam(n,1),Gam(n,1))))
    ok1=all([(4*x-y)/3 for x,y in zip(T(n,Fr(1,2)),T(n,Fr(0)))]==mul(r[n],inv(beta(n))) for n in range(Nmax+1))
    ok2=True
    for lam in (Fr(0),Fr(1,2),Fr(1,3)):
        for m in range(1,Nmax+1):
            N=lin(m,1); N3=mul(mul(N,N),N)
            rhs=[(x-2*y)/3 for x,y in zip(mul(N3,T(m,lam)),mul(N3,T(m-1,lam)))]; rhs[3]-=(lam**3+(1-lam)**3)/3
            ok2&= mul(N,U(m,lam))==rhs
    return ok1,ok2
if __name__=='__main__':
    args=sys.argv[1:]; jet='--jet' in args; six='--6a' in args; args=[x for x in args if not x.startswith('--')]
    fams=list(FAM) if args[0]=='all' else [args[0]]
    if six: print('lem:interp6A4 (1),(2) exact mod v^4 for n,m<=8:',lemma6a())
    for nm in fams:
        a,b,c=FAM[nm]
        for p in map(int,args[1:]):
            if c%p==0 or (a*a!=4*c and (a*a-4*c)%p==0): continue
            M=min(p-1,12); res=check(a,b,c,p,M,jet)
            if six and nm=='6A': res['thm:DL6A_min_vp']=check6a(p)
            print(nm,p,res,flush=True)
