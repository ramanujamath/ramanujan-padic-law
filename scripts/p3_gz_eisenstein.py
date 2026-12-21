"""Round 8 of the conj:P3 thread (sec/cycles.tex, prop:P3archEis): the Eisenstein side of (GKZ_6).

For z in {-1/12, 1/100} take the single CM pair (tau_z, u_+) on X_0(6)^2 (tau_z = (1+i)/2 resp. i/sqrt2, u_+ =
1/2 + i/(2 sqrt3)), the lattice L = [[a,b],[6c,d]] in (M_2(Q), det) of [BLY, section 2.5], and the F-structure
J z = S1 z S2 / CC with S1, S2 the CM matrices of tau_z and u_+ (F = Q(sqrt3), resp. Q(sqrt6); E = F(sqrt-3)).
For m >= 1 put lambda = m/2 + b sqrt(DF) >> 0 (Tr lambda = m) and
    S_m = sum_lambda b * tildeW_lambda * log N(p),   Diff(W_alpha, lambda) = {p},
the coefficient sum of the incoherent Eisenstein series in [BEY21, Thm 5.10] / [BLY, (5.3)] for the input q^{-m}
(Hecke correspondence T_m in the first factor), with lambda - lambda' = 2 b sqrt(DF).  Local factors at 2 and 3 are
counted (I_k = vol(P^{-k}) vol{y in L_v : Q_alpha(y) - lambda in P^k d^{-1}}, as in conjB_L8_archimedean_whittaker_lib.py,
lattice taken mod 2^5 resp. 3^3), Diff at 2, 3 by Hilbert symbols (lambda/alpha, -3), at l >= 5 the standard rules
(rho_v(lambda) = ord+1 at split places of E/F, (ord+1)/2 at the Diff place).  Checked: for f = 1, every prime f = p
and several composite f prime to 6 den(z),
    S_z(D f^2) = c_z * [ sum_{g | f} mu(g) chi_F(g) g S_{f/g} ]   prime by prime,
where S_z(d) = sum_x chi_{-3}(x/2) x log F_d((3|d|-x^2)/4) is the right side of (GKZ_6) halved, the terms with
Diff at the prime above 2 enter with weight 1/2 relative to the others, and c_z (18 for -1/12, 36 for 1/100) is fixed
at f = 1.  Exact rational arithmetic, no numerics.
Usage: python3 p3_gz_eisenstein.py z f1 f2 ...      (one json line per f; f = 1 is always run first)
"""
import sys, json
from fractions import Fraction as Fr
import numpy as np, runpy, os
HERE=os.path.dirname(os.path.abspath(__file__))
GC=runpy.run_path(os.path.join(HERE,'p3_gz_closed.py'))
from sympy import factorint, sqrt_mod, divisors

def ordp(n,p):
    n=abs(int(n))
    if n==0: return 10**9
    k=0
    while n%p==0: n//=p; k+=1
    return k
class Local:
    def __init__(s,p,e,N,S1,S2,CC,DF,shift=None):
        s.p=p; s.DF=DF; s.CC=CC
        R=np.arange(p**e,dtype=np.int64)
        x,y,u,v=[t.ravel() for t in np.meshgrid(R,R,R,R,indexing='ij')]
        Np=p**ordp(N,p)
        a,b,c,d=x,y,Np*u,v
        if shift is not None:   # coset mu + L_p, mu = rational matrix with denominators prime to... (scaled by den)
            pass
        s.det=a*d-b*c
        z=[[a,b],[c,d]]
        mm=lambda A,Z: [[A[i][0]*Z[0][j]+A[i][1]*Z[1][j] for j in range(2)] for i in range(2)]
        mm2=lambda Z,A: [[Z[i][0]*A[0][j]+Z[i][1]*A[1][j] for j in range(2)] for i in range(2)]
        Jz=mm2(mm(S1,z),S2)
        sm=[[Jz[i][j]+z[i][j] for j in range(2)] for i in range(2)]
        dJ=Jz[0][0]*Jz[1][1]-Jz[0][1]*Jz[1][0]; ds=sm[0][0]*sm[1][1]-sm[0][1]*sm[1][0]
        s.Bq=ds-dJ-s.det            # = CC * B(Jz, z)
        s.n=len(s.det); s.volL=Fr(1,Np)
        disc=DF if DF%4==1 else 4*DF
        s.dord=ordp(disc,p); s.ram=(disc%p==0)
    def ords(s,t0,t1):
        DQ=4*s.DF*s.CC
        M=DQ*2*t0.denominator*t1.denominator
        A=s.det*(M//2)-int(t0*M); B=s.Bq*(M//DQ)-int(t1*M)
        p=s.p
        if p==2:
            Nn=(A.astype(np.uint64)*A.astype(np.uint64) - np.uint64(s.DF)*B.astype(np.uint64)*B.astype(np.uint64))
            o=np.full(Nn.shape,63,dtype=np.int64); nz=Nn!=0
            low=Nn[nz]&(~Nn[nz]+np.uint64(1)); o[nz]=np.log2(low.astype(np.float64)).astype(np.int64)
        else:
            E=13 if p==3 else 10; m=p**E
            A2=A%m; B2=B%m; Nn=(A2*A2-s.DF*B2*B2)%m
            o=np.zeros(Nn.shape,dtype=np.int64); cur=Nn.copy(); alive=cur!=0; o[~alive]=E
            for k in range(E):
                dv=alive&(cur%p==0); o[dv]+=1; cur[dv]//=p; alive=dv
        mo=ordp(M,p)
        if s.ram: return o-2*mo          # ord_v(N x) = ord_v(x) (f=1), ord_v(M) = 2 ord_p M
        return o//2-mo                    # inert: ord_p(N x) = 2 ord_v(x)
def whittaker_coeffs(loc,t0,t1,K):
    o=loc.ords(t0,t1)
    q=loc.p if loc.ram else loc.p**2
    I=[]
    for k in range(K+1):
        cnt=int(np.sum(o>=k-loc.dord))
        I.append(Fr(q)**k*loc.volL*Fr(cnt,loc.n))
    return [I[0]]+[I[k]-I[k-1] for k in range(1,K+1)]

GC=runpy.run_path('/home/claude/ramanujan-padic-law/scripts/p3_gz_closed.py')
def hil(a,b,p):
    """Hilbert symbol (a,b)_p over Q_p, a,b rational"""
    from sympy import legendre_symbol
    def sp(x):
        x=Fr(x); n,d=x.numerator,x.denominator; v=0
        while n%p==0: n//=p; v+=1
        while d%p==0: d//=p; v-=1
        return v, n*d
    va,ua=sp(a); vb,ub=sp(b)
    if p==2:
        ua%=8; ub%=8
        e=lambda u: ((u-1)//2)%2; w=lambda u: ((u*u-1)//8)%2
        s=e(ua)*e(ub)+va*w(ub)+vb*w(ua)
        return -1 if s%2 else 1
    s=(-1)**(va*vb*((p-1)//2)%2)
    s*=legendre_symbol(ua%p,p)**vb if vb%2 else 1
    s*=legendre_symbol(ub%p,p)**va if va%2 else 1
    return s
def ordv_split(t0,t1,l,sgn,DF,K=40):
    s=int(sqrt_mod(DF,l**K)); m=l**K
    val=(t0.numerator*pow(t0.denominator,-1,m)+sgn*s*t1.numerator*pow(t1.denominator,-1,m))%m
    return ordp(val,l) if val else K
SER={'-1/12':dict(form=(2,-2,1),DF=3),'1/100':dict(form=(2,0,1),DF=6)}
class Book:
    def __init__(s,z,e2=5,e3=3):
        A,B,C=SER[z]['form']; s.DF=DF=SER[z]['DF']; s.z=z
        S1=[[B,2*C],[-2*A,-B]]; S2=[[-3,2],[-6,3]]
        import cmath
        tau=(-B+cmath.sqrt(B*B-4*A*C))/(2*A)
        l1=-(2*A*tau+B); l2=1j*3**0.5
        CC=int(round((l1*l2/DF**0.5).real)); assert abs(l1*l2/DF**0.5-CC)<1e-9
        s.L2=Local(2,e2,6,S1,S2,CC,DF); s.L3=Local(3,e3,6,S1,S2,CC,DF)
        JI=np.array(S1)@np.array(S2); s.a0=Fr(1,2); s.a1=Fr(int(JI[0,0]+JI[1,1]),CC)/(4*DF)
        s.Na=s.a0**2-DF*s.a1**2
    def S(s,m,bden=48):
        DF=s.DF; t0=Fr(m,2); tot={}
        K=int(m/(2*DF**0.5)*bden)+1
        for k in range(-K,K+1):
            b=Fr(k,bden)
            if DF*b*b>=t0*t0: continue
            c2=whittaker_coeffs(s.L2,t0,b,10)
            if not any(c2): continue
            c3=whittaker_coeffs(s.L3,t0,b,6)
            if not any(c3): continue
            W2=sum(c2); W3=sum(c3)
            d2=-sum(i*c for i,c in enumerate(c2)); d3=-sum(i*c for i,c in enumerate(c3))
            Nl=t0*t0-DF*b*b; x=Nl/s.Na
            diff=[]
            if hil(x,-3,2)==-1: diff.append((2,None))
            if hil(x,-3,3)==-1: diff.append((3,None))
            rho=Fr(1)
            ls=(set(factorint(abs(Nl.numerator)))|set(factorint(abs(s.Na.numerator))))-{2,3}
            for l in sorted(ls):
                if pow(DF%l,(l-1)//2,l)==1:           # split in F
                    for sg in (1,-1):
                        kl=ordv_split(t0,b,l,sg,DF); ka=ordv_split(s.a0,s.a1,l,sg,DF)
                        if pow((-3)%l,(l-1)//2,l)==1: rho*=kl+1      # E_v/F_v split
                        else:
                            if (kl-ka)%2: diff.append((l,kl))
                            elif kl%2: rho*=0
                else:                                   # inert in F: E_v/F_v split
                    rho*=ordp(Nl.numerator,l)//2+1
            if len(diff)!=1 or rho==0: continue
            p0,k0=diff[0]
            f2=d2 if p0==2 else W2; f3=d3 if p0==3 else W3
            other=Fr(k0+1,2) if p0 not in (2,3) else 1
            tW=f2*f3*other*rho
            tot[p0]=tot.get(p0,0)+b*tW
        return {l:v for l,v in tot.items() if v}

if __name__=='__main__':
    def mu(g): f=factorint(g); return 0 if any(e>1 for e in f.values()) else (-1)**len(f)
    def chiF(z,g):
        c=1
        for q,e in factorint(g).items(): c*=GC['eps_p'](z,q)**e
        return c
    z=sys.argv[1]; fs=[int(a) for a in sys.argv[2:]]
    bk=Book(z); Scache={}
    def S(m):
        if m not in Scache: Scache[m]=bk.S(m)
        return Scache[m]
    c=None; out=[]
    for f in [1]+fs:
        comb={}
        for g in divisors(f):
            k=mu(g)*chiF(z,g)*g
            if k:
                for l,v in S(f//g).items(): comb[l]=comb.get(l,0)+k*v
        comb={l:(v if l==2 else 2*v) for l,v in comb.items() if v}      # 2-adic Diff terms with weight 1/2 relative
        ph=GC['Phi'](z,GC['SER'][z]['D']*f*f); K=GC['SER'][z]['K']
        Ssum={l:Fr(v)/(-2*K) for l,v in ph.items()}
        if f==1: c=Ssum[2]/comb[2]
        ok={l:Ssum.get(l,0)==c*comb.get(l,0) for l in set(comb)|set(Ssum)}
        row={'z':z,'f':f,'c':str(c),'all_match':all(ok.values()),'primes':sorted(int(l) for l in Ssum)}
        out.append(row); print(json.dumps(row),flush=True)
