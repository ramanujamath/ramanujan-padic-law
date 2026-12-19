"""p-adic counterpart of obs:eisc (2026-12-19): the depleted double Eichler integral theta^{-2} h^flat of the C-family form h = F^2 sqrt(P),
as a function of x mod p, equals sqrt(P(x)) R0(x) / H_F(x)^((p-1)/2) with R0 a polynomial (H_F = truncation of F below p).
At an ordinary CM point z (H_F(z) != 0 mod p) we test   -2b z B theta^{-2}h^flat(z)/sqrt(P(z)) == c L(3-p,chi_D)  (mod p),
c the coefficient of obs:eisc. Prints the ratio for each series of L8 and (10,3,9); "ss" = supersingular (H_F(z) == 0).
Usage: python3 scripts/conjB_katz_eisenstein_modp.py L8|1039 p1 p2 ..."""
import sys
from fractions import Fraction as Fr
def run(a,b,c,bd,p,N):
    # series mod p arithmetic
    def mul(A,B):
        C=[0]*N
        for i,x in enumerate(A):
            if x:
                for j in range(N-i): C[i+j]=(C[i+j]+x*B[j])%p
        return C
    def comp(Aser,S):  # A(S(x)), S[0]=0
        R=[0]*N; Pw=[1]+[0]*(N-1)
        for k in range(N):
            if k: Pw=mul(Pw,S)
            if Aser[k]: R=[(R[i]+Aser[k]*Pw[i])%p for i in range(N)]
        return R
    # u_n, w_n for t-line; need q(t) then x(t); compute q(x) by series reversion mod p? q(t)=t exp(g/f) has p-integral? mirror maps p-integral: use exact Fractions up to N then reduce
    import fractions
    u=[Fr(1),Fr(b)]
    for n in range(1,N): u.append(((a*n*n+a*n+b)*u[n]-c*n*n*u[n-1])/((n+1)**2))
    w=[Fr(0)]*(N+1)
    for n in range(1,N+1):
        m=n-1; val=-2*n*u[n]+(a*m*m+a*m+b)*w[m]+(2*a*m+a)*u[m]
        if n>=2: m2=n-2; val-=c*((m2+1)**2*w[m2]+2*(m2+1)*u[m2])
        w[n]=val/(n*n)
    # exact series ops with Fractions for mirror map (N moderate)
    def mulF(A,B):
        C=[Fr(0)]*N
        for i,x in enumerate(A):
            if x:
                for j in range(N-i): C[i+j]+=x*B[j]
        return C
    def invF(A):
        B=[Fr(0)]*N; B[0]=1/A[0]
        for n in range(1,N): B[n]=-sum(A[k]*B[n-k] for k in range(1,n+1))*B[0]
        return B
    def expF(A):
        B=[Fr(0)]*N; B[0]=Fr(1)
        for n in range(1,N): B[n]=sum(k*A[k]*B[n-k] for k in range(1,n+1))/n
        return B
    gf=mulF(w[:N],invF(u[:N])); qt=[Fr(0)]+expF(gf)[:N-1]
    t=[Fr(0),Fr(1)]+[Fr(0)]*(N-2); t2=mulF(t,t); t3=mulF(t2,t)
    num=[t[i]-a*t2[i]+c*t3[i] for i in range(N)]; den=[(1 if i==0 else 0)-c*t2[i] for i in range(N)]
    xt=mulF(num,invF(mulF(den,den)))   # x as series in t
    md=lambda r: r.numerator*pow(r.denominator,-1,p)%p
    xtp=[md(r) for r in xt]; qtp=[md(r) for r in qt]
    # revert x(t) mod p to get t(x), then q(x)=q(t(x))
    def revert(S):
        T=[0,1]+[0]*(N-2)
        for _ in range(N.bit_length()+2):
            E=comp(S,T); Dd=[(E[i]-(1 if i==1 else 0))%p for i in range(N)]
            dS=[(k+1)*S[k+1]%p for k in range(N-1)]+[0]
            DS=comp(dS,T)
            # inverse of DS
            I=[0]*N; I[0]=pow(DS[0],-1,p)
            for n in range(1,N): I[n]=(-sum(DS[k]*I[n-k] for k in range(1,n+1))*I[0])%p
            T=[(T[i]-x)%p for i,x in enumerate(mul(Dd,I))]
        return T
    tx=revert(xtp); qx=comp(qtp,tx)
    # h coefficients a_n from Eisenstein combination bd {d: coeff} with E4(q^d)
    def sig3(n): return sum(k**3 for k in range(1,n+1) if n%k==0)
    an=[0]*N
    for n in range(1,N):
        s=Fr(0)
        for d,cf in bd.items():
            if n%d==0: s+=cf*240*sig3(n//d)
        an[n]=md(s)
    psi_q=[0]+[an[n]*pow(n,p-3,p)%p if n%p else 0 for n in range(1,N)]
    Psi=comp(psi_q,qx)
    # H_F(x) truncation of F=sum binom(2n,n)u_n x^n
    from math import comb
    v=[md(comb(2*n,n)*u[n]) for n in range(N)]
    HF=[v[n] if n<p else 0 for n in range(N)]
    return Psi,HF,v,mul
from fractions import Fraction as Fr
import sympy
fam=sys.argv[1]
cfg={'L8':((12,4,32),{1:Fr(-1,30),2:Fr(11,30),4:Fr(-22,15),8:Fr(32,15)},-4,[('1/64',1,6,-6),('1/1600',61,462,-46),('-1/128',7,30,14),('-1/768',11,70,Fr(34,3)),('-1/156800',2081,24882,66)]),
     '1039':((10,3,9),{1:Fr(-1,30),2:Fr(2,15),3:Fr(-3,10),6:Fr(6,5)},-3,[('1/100',3,16,-9),('1/324',13,80,-21),('-1/108',13,56,24),('-1/12',3,8,6),('1/54',1,5,Fr(-33,8)),('-1/2700',253,1976,114)])}
(a,b,c),bd,D,series=cfg[fam]
def Lval(D,p):
    N=abs(D); k=p-2
    Bk=sum(sympy.kronecker_symbol(D,x)*sympy.bernoulli(k,sympy.Rational(x,N)) for x in range(1,N+1))*sympy.Integer(N)**(k-1)
    Lv=-Bk/k; return int(Lv.p*pow(int(Lv.q),-1,p))%p
for p in [int(x) for x in sys.argv[2:]]:
    N=(p-1)**2//2+12
    Psi,HF,v,mul=run(a,b,c,bd,p,N)
    X=Psi
    for _ in range((p-1)//2): X=mul(X,HF)
    P=[1,(-4*a)%p,(16*c)%p]+[0]*(N-3)
    r=[0]*N; r[0]=1; inv2=pow(2,-1,p)
    for n in range(1,N): r[n]=(P[n]-sum(r[k]*r[n-k] for k in range(1,n)))*inv2%p
    I=[0]*N; I[0]=1
    for n in range(1,N): I[n]=(-sum(r[k]*I[n-k] for k in range(1,n+1)))%p
    R0=mul(X,I); tail=next((i for i in range(N) if all(x==0 for x in R0[i:])),None)
    assert tail is not None and tail<N-5, (p,tail,N)
    L=Lval(D,p); chi=int(sympy.kronecker_symbol(D,p))
    out=[]
    for zs,A,B,cc in series:
        z=Fr(zs); 
        if z.denominator%p==0 or (A*B)%p==0: out.append(None); continue
        zp=z.numerator*pow(z.denominator,-1,p)%p
        Hz=sum(HF[n]*pow(zp,n,p) for n in range(p))%p
        if Hz==0: out.append('ss'); continue
        R0z=sum(R0[n]*pow(zp,n,p) for n in range(tail))%p
        E=(-2*b*zp*B*R0z*pow(pow(Hz,(p-1)//2,p),-1,p))%p
        cl=(Fr(cc).numerator*pow(Fr(cc).denominator,-1,p)*L)%p
        out.append((E*pow(cl,-1,p))%p if cl else ('E',E))
    print(p,'chi',chi,'ratio E/(cL) per series:',[ (x if not isinstance(x,int) else (x if x<=p//2 else x-p)) for x in out],flush=True)
