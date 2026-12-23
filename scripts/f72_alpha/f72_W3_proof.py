#!/usr/bin/env python3
"""Exact certificate proving (W3) for (17,6,72), hence alpha_p == 90 chi_{-3}(p) L(3-p,chi_{-3}) (thm:f72alpha).

All arithmetic is exact, in K = Q(zeta12) = Q[x]/(x^4 - x^2 + 1). For each class c = p mod 12
(c in 1,5,7,11), Frobenius on Z[zeta12][1/6]/p is sigma_c: x -> x^c, and z^p == sigma_c(z) (mod p).
 1. T := 4 W3 - 5 C_p is written through lem:f72dual / cor:f72dilog as sum_z T_z Li2(z).
 2. Exact linear algebra over K finds lambda_r with sum_r lambda_r D_r(z) = T_z for every z that is not
    a 12th root of unity, where D_r runs over the relations (E_{a,b}) (a,b in the eight points Bc) and
    the inversions Li2(z) - sigma_c(z) Li2(1/z) = 0. Hence T = sum_zeta g_zeta Li2(zeta) + sum d_{ab} Li1(a)Li1(b).
 3. Li2(zeta^j) = sum_r zeta^{jr} s_r, s_r = (1/288)(beta(r/12) - beta(t_r/12)), t_r == r - c (mod 12),
    beta = B_{p-2}; beta(j/12) in terms of beta(1/3), beta(1/4) by B_n(1-x) = -B_n(x) and the
    multiplication theorem. The root-of-unity part must vanish identically.
 4. Li1(a) = -(sigma(a) l(a) + sigma(1-a) l(1-a)), l(z) = (z^p - sigma(z))/(p sigma(z)) additive,
    l(root of unity) = 0, l(2) = q2, l(3) = q3, l(2+sqrt3) = le. The Li1-product part must be 2 q2^2.
 5. Consistency check (C_p itself is taken from Mattarei-Tauraso): Step 3 applied to 2(Li2(zeta6) + Li2(zeta6^{-1})) gives (1/2) chi_{-3}(p) beta(1/3).
 6. Numerical check of the formula for s_r at all primes 13 <= p < 400.
Writes data/anomalous/outside/f72_W3_proof.txt (results and the lambda_r of each class).
"""
import os
from fractions import Fraction as Fr
# Q(zeta12) = Q[x]/(x^4 - x^2 + 1)
class K:
    __slots__=('c',)
    def __init__(self,c):
        c=list(c)+[0]*(4-len(c)) if len(c)<4 else list(c)
        # reduce if longer
        c=[Fr(v) for v in c]
        while len(c)>4:
            t=c.pop()  # coefficient of x^n, n=len(c)
            n=len(c)
            # x^n = x^(n-4)*x^4 = x^(n-4)*(x^2 - 1)
            c[n-2]+=t; c[n-4]-=t
        self.c=tuple(c)
    def __add__(s,o): o=K.of(o); return K([a+b for a,b in zip(s.c,o.c)])
    __radd__=__add__
    def __neg__(s): return K([-a for a in s.c])
    def __sub__(s,o): return s+(-K.of(o))
    def __rsub__(s,o): return K.of(o)-s
    def __mul__(s,o):
        o=K.of(o); r=[Fr(0)]*7
        for i,a in enumerate(s.c):
            if a:
                for j,b in enumerate(o.c):
                    if b: r[i+j]+=a*b
        return K(r)
    __rmul__=__mul__
    def __eq__(s,o): return s.c==K.of(o).c
    def __hash__(s): return hash(s.c)
    def iszero(s): return all(v==0 for v in s.c)
    @staticmethod
    def of(v): return v if isinstance(v,K) else K([v])
    def inv(s):
        # solve s*y = 1 via 4x4 linear system
        M=[]
        basis=[K([1]),K([0,1]),K([0,0,1]),K([0,0,0,1])]
        cols=[(s*b).c for b in basis]
        A=[[cols[j][i] for j in range(4)]+[Fr(1 if i==0 else 0)] for i in range(4)]
        for c in range(4):
            pr=next(i for i in range(c,4) if A[i][c]!=0)
            A[c],A[pr]=A[pr],A[c]; pv=A[c][c]; A[c]=[v/pv for v in A[c]]
            for i in range(4):
                if i!=c and A[i][c]!=0:
                    f=A[i][c]; A[i]=[a-f*b for a,b in zip(A[i],A[c])]
        return K([A[i][4] for i in range(4)])
    def __truediv__(s,o): return s*K.of(o).inv()
    def __rtruediv__(s,o): return K.of(o)*s.inv()
    def __pow__(s,n):
        if n<0: return s.inv()**(-n)
        r=K([1]); b=s
        while n:
            if n&1: r=r*b
            b=b*b; n>>=1
        return r
    def sigma(s,c):
        x=K([0,1]); xc=x**c; r=K([0]); pw=K([1])
        for a in s.c:
            r=r+a*pw; pw=pw*xc
        return r
    def __repr__(s): return 'K'+str(tuple(str(v) for v in s.c))
X=K([0,1]); ONE=K([1]); ZERO=K([0])
I=X**3; S3=X+X**11
assert I*I==K([-1]) and S3*S3==K([3])
MU12=[X**k for k in range(12)]

def certificate(c):
    mu=set(MU12)
    sg=lambda z: z.sigma(c)
    isroot=lambda z: z in mu
    def Zexpr(a,b):
        d={}
        def add(z,co):
            if z.iszero() or z==ONE: return          # Li2(0)=0, Li2(1)=H^{(2)}_{p-1}==0
            d[z]=d.get(z,ZERO)+co
        add(b,ONE); add(ONE-b,-ONE)
        if not (ONE-b).iszero(): add(-(ONE-a)*b/(ONE-b), sg(ONE-b))
        add(ONE-a, sg(b))
        return d
    def addto(D,E,co=ONE):
        for k,v in E.items(): D[k]=D.get(k,ZERO)+co*v
    T={}
    for e in (1,-1):
        for f in (1,-1):
            addto(T,Zexpr(e*S3,f*I),K([4])); addto(T,Zexpr(e*I*S3,K([f])),K([-5])); addto(T,Zexpr(K([e]),K([f])),K([5]))
    T={k:v for k,v in T.items() if not v.iszero()}
    z6=(ONE+I*S3)/2
    Bc=[-I,ONE-I,(I-S3)/2,(ONE+S3)/(ONE-I),K([-1]),(I+S3)/2,z6,-I/z6]
    rels=[]
    for i,a in enumerate(Bc):
        for j,b in enumerate(Bc):
            if j>=i:
                D={}; addto(D,Zexpr(a,b)); addto(D,Zexpr(b,a))
                ab=a*b
                if not ab.iszero() and ab!=ONE: D[ab]=D.get(ab,ZERO)-ONE
                rels.append((D,('E',a,b)))
    U=set(T)
    for D,_ in rels: U|=set(D)
    for z in list(U):
        if not isroot(z):
            iz=ONE/z
            rels.append(({z:ONE-sg(z)} if iz==z else {z:ONE, iz:-sg(z)},('inv',z)))
            U.add(iz)
    unk=[z for z in U if not isroot(z)]
    def norm(z):
        w=ONE
        for e in (1,5,7,11): w=w*z.sigma(e)
        return w.c[0]
    def only23(q):
        for v in (abs(q.numerator),q.denominator):
            for pr in (2,3):
                while v%pr==0: v//=pr
            if v!=1: return False
        return True
    global NORMS_OK
    # what the proof needs: a, b and 1-b units in Z[zeta12][1/6] for the points used in (E_{a,b}) and in T
    # (so the lemma's third term is (1-b)^p Li2(-(1-a)b/(1-b)) with p-integral argument); the inverted
    # arguments are checked after the solve.
    pts=list(Bc)+[I,-I,K([-1]),S3,-S3,I*S3,-I*S3]
    NORMS_OK=all(only23(norm(z)) and only23(norm(ONE-z)) for z in pts)
    n=len(unk); m=len(rels)
    A=[[rels[r][0].get(unk[j],ZERO) for r in range(m)]+[T.get(unk[j],ZERO)] for j in range(n)]
    piv=[];rr=0
    for col in range(m):
        pr=next((i for i in range(rr,n) if not A[i][col].iszero()),None)
        if pr is None: continue
        A[rr],A[pr]=A[pr],A[rr]; iv=A[rr][col].inv(); A[rr]=[x*iv for x in A[rr]]
        for i in range(n):
            if i!=rr and not A[i][col].iszero():
                f=A[i][col]; A[i]=[x-f*y for x,y in zip(A[i],A[rr])]
        piv.append(col); rr+=1
    cons=all(not(all(A[i][k].iszero() for k in range(m)) and not A[i][m].iszero()) for i in range(n))
    lam=[ZERO]*m
    for i,col in enumerate(piv): lam[col]=A[i][m]
    # independent verification of the certificate: sum lam_r D_r == T off the roots of unity
    chk={}
    for r in range(m):
        if lam[r].iszero(): continue
        for z,v in rels[r][0].items(): chk[z]=chk.get(z,ZERO)+lam[r]*v
    ver=all((chk.get(z,ZERO)-T.get(z,ZERO)).iszero() for z in set(chk)|set(T) if not isroot(z))
    res={}
    for z,v in T.items():
        if isroot(z): res[('L',z)]=res.get(('L',z),ZERO)+v
    for r,(D,kn) in enumerate(rels):
        if lam[r].iszero(): continue
        for z,v in D.items():
            if isroot(z): res[('L',z)]=res.get(('L',z),ZERO)-lam[r]*v
        if kn[0]=='E': res[('P',kn[1],kn[2])]=res.get(('P',kn[1],kn[2]),ZERO)+lam[r]
    res={k:v for k,v in res.items() if not v.iszero()}
    used=[(lam[r],rels[r][1]) for r in range(m) if not lam[r].iszero()]
    NORMS_OK=NORMS_OK and all(only23(norm(kn[1])) for lamr,kn in used if kn[0]=='inv')
    return cons, ver, n, m, rr, res, used

BETA={12:(Fr(0),Fr(0)),6:(Fr(0),Fr(0)),4:(Fr(1),Fr(0)),3:(Fr(0),Fr(1)),2:(Fr(5),Fr(0)),1:(Fr(10),Fr(5)),5:(Fr(-10),Fr(5))}
for j in (7,8,9,10,11): BETA[j]=tuple(-x for x in BETA[12-j])
def s_r(r,c):
    r=r%12 or 12; t=(r-c)%12 or 12
    return tuple((x-y)/288 for x,y in zip(BETA[r],BETA[t]))
def Lroot(j,c):   # Li2(zeta^j) as (coef beta(1/3), coef beta(1/4)) in K
    out=[ZERO,ZERO]
    for r in range(12):
        sr=s_r(r,c); co=X**((j*r)%12)
        out[0]=out[0]+co*sr[0]; out[1]=out[1]+co*sr[1]
    return out
ELL=[(ONE-I,{'q2':Fr(1,2)}),(ONE+I,{'q2':Fr(1,2)}),(K([2]),{'q2':Fr(1)}),
     (ONE-X,{'le':Fr(-1,2)}),(ONE-X**11,{'le':Fr(-1,2)}),(ONE-X**5,{'le':Fr(1,2)}),(ONE-X**7,{'le':Fr(1,2)}),
     (ONE-X**4,{'q3':Fr(1,2)}),(ONE-X**8,{'q3':Fr(1,2)}),
     ((ONE+S3)/(ONE-I),{'le':Fr(1,2)}),(-(I+S3)/(ONE-I),{'q2':Fr(1,2)})]
def ell(z):
    if z in MU12: return {}
    for w,d in ELL:
        if w==z: return d
    raise ValueError(z)
def evaluate(res,c):
    sg=lambda z: z.sigma(c)
    Lp=[ZERO,ZERO]
    for key,v in res.items():
        if key[0]=='L':
            j=next(k for k in range(12) if MU12[k]==key[1]); lr=Lroot(j,c)
            Lp[0]=Lp[0]+v*lr[0]; Lp[1]=Lp[1]+v*lr[1]
    def L1(a):
        out={}
        for w in (a,ONE-a):
            for k,v in ell(w).items(): out[k]=out.get(k,ZERO)-sg(w)*v
        return out
    P={}
    for key,v in res.items():
        if key[0]=='P':
            for ka,va in L1(key[1]).items():
                for kb,vb in L1(key[2]).items():
                    kk=tuple(sorted((ka,kb))); P[kk]=P.get(kk,ZERO)+v*va*vb
    return Lp,{k:v for k,v in P.items() if not v.iszero()}

out=[]
def log(s): print(s); out.append(s)
allok=True
for c in (1,5,7,11):
    cons,ver,n,m,rk,res,used=certificate(c)
    Lp,P=evaluate(res,c)
    ok=NORMS_OK and cons and ver and Lp[0].iszero() and Lp[1].iszero() and P=={('q2','q2'):K([2])}
    allok&=ok
    log(f"p == {c} mod 12: points a, b, 1-b of (E) and inverted arguments have norms 2^a 3^b: {NORMS_OK}; unknowns {n}, relations {m}, rank {rk}, certificate solvable {cons}, verified {ver}, "
        f"root-of-unity part (beta(1/3), beta(1/4)) = ({Lp[0]}, {Lp[1]}), Li1-product part = {P}: {'OK' if ok else 'FAIL'}")
    log(f"  {len(used)} nonzero multipliers:")
    for lamr,kn in used:
        log(f"    {lamr}  x  {kn[0]}{tuple(str(x) for x in kn[1:])}")
    Cb=Lroot(2,c); Cb2=Lroot(10,c)
    Cc=[2*(Cb[0]+Cb2[0]),2*(Cb[1]+Cb2[1])]
    chi3=1 if c%3==1 else -1
    okC=Cc[0]==K([Fr(chi3,2)]) and Cc[1].iszero()
    allok&=okC
    log(f"  C_p = 2(Li2(zeta6)+Li2(zeta6^-1)) = {Cc[0]} beta(1/3) + {Cc[1]} beta(1/4); expected chi_-3(p)/2 = {Fr(chi3,2)}: {okC}")
# numerical check of s_r
inv=lambda x,p: pow(x%p,p-2,p)
bad=0; P_=[q for q in range(13,400) if all(q%d for d in range(2,int(q**.5)+1))]
for p in P_:
    c=p%12
    H3=sum(inv(k*k,p) for k in range(1,p//3+1))%p; H4=sum(inv(k*k,p) for k in range(1,p//4+1))%p
    b3=2*(1 if p%3==1 else -1)*H3%p; b4=2*(1 if p%4==1 else -1)*H4%p
    for r in range(12):
        sr=s_r(r,c)
        pred=(int(sr[0]*288)*b3+int(sr[1]*288)*b4)*inv(288,p)%p
        act=sum(inv(k*k,p) for k in range(1,p) if k%12==r)%p
        bad+=pred!=act
log(f"s_r formula (beta(1/3) = 2 chi_-3(p) H2_[p/3], beta(1/4) = 2 chi_-4(p) H2_[p/4]) at {len(P_)} primes 13<=p<400: failures {bad}")
log("ALL OK" if allok and bad==0 else "SOMETHING FAILED")
d=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data','anomalous','outside')
open(os.path.join(d,'f72_W3_proof.txt'),'w').write('\n'.join(out)+'\n')
