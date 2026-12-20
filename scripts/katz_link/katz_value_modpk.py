"""Katz link, round 2 (2026-12-20): the value at an ordinary CM point of Katz's p-adic Eisenstein series
theta^{-2}h^flat = sum_{p not | n} h_n n^{-2} q^n, modulo p^K, for the C-family series.

G = theta^{-2}h^flat / sqrt(P(x)) is a function on the x-line (prop:descent), and on the ordinary locus it is,
modulo p^K, R(x)/H(x)^M with H(x) = sum_{n<p} C(2n,n) u_n x^n and R a polynomial (M = p^(K-1)(p-1)/2 is checked:
the 80 coefficients past the degree of R vanish). We evaluate V = -2 b z B G(z) mod p^K and compare with
  c_z * L(3-p, chi_D)                (the rational value used in Conjecture B)
  (1 - chi_D(p) p) c_z L_p(2, chi_D omega^{-1})   (Kubota-Leopoldt; prop:katzeis is the case K=1 of either).
Observed: the second ratio is 1 modulo p^K (obs:katzexact).
The nome is computed from the eta quotient t(q) of lem:hform (integer coefficients), so no mirror-map denominators occur.
Usage: python3 scripts/katz_link/katz_value_modpk.py FAMILY K p1 p2 ...
"""
import sys, os
from fractions import Fraction as Fr
from math import comb
import flint
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from conjB_eis_series import cfg as SER
ETA = {'L8':{1:4,4:2,8:4,2:-10}, '1039':{1:4,6:8,2:-8,3:-4}, '17672':{1:5,3:1,4:5,6:2,12:1,2:-14},
       'L9':{1:3,4:3,18:9,2:-9,9:-3,36:-3}, 'Leg32':{1:8,4:16,2:-24}, 'Leg54':{1:12,4:12,6:36,2:-36,3:-12,12:-12},
       '6A':{1:3,6:9,2:-3,3:-9}}
GAM={'L8':{1:Fr(-1,30),2:Fr(11,30),4:Fr(-22,15),8:Fr(32,15)}, '1039':{1:Fr(-1,30),2:Fr(2,15),3:Fr(-3,10),6:Fr(6,5)},
 '17672':{1:Fr(-1,24),2:Fr(7,12),3:Fr(3,8),4:Fr(-2,3),6:Fr(-21,4),12:Fr(6)},
 'L9':{1:Fr(-1,40),2:Fr(9,20),3:Fr(21,20),4:Fr(-2,5),6:Fr(-189,10),9:Fr(-81,40),12:Fr(84,5),18:Fr(729,20),36:Fr(-162,5)},
 'Leg32':{1:Fr(-1,15),2:Fr(16,15)}, 'Leg54':{1:Fr(-1,10),2:Fr(9,5),3:Fr(-9,10),4:Fr(-8,5),6:Fr(81,5),12:Fr(-72,5)},
 '6A':{1:Fr(-1,40),2:Fr(-1,10),3:Fr(9,40),6:Fr(9,10)}, 'L5':{1:Fr(-1,24),5:Fr(25,24)}}

def tq_series(fam, N):
    """t(q) as a list of integers, q^1 coefficient first at index 1."""
    if fam=='L5':
        ex={}
        c=[0]*N; c[0]=1
        for n in range(1,N):
            e=5*{0:0,1:1,4:1,2:-1,3:-1}[n%5]
            # multiply by (1-q^n)^e
            for _ in range(abs(e)):
                if e>0:
                    for k in range(N-1,n-1,-1): c[k]-=c[k-n]
                else:
                    for k in range(n,N): c[k]+=c[k-n]
        return [0]+c[:N-1]
    ex=ETA[fam]; shift=sum(d*r for d,r in ex.items())//24
    c=[0]*N; c[0]=1
    for d,r in ex.items():
        for n in range(1,N):
            if d*n>=N: break
            m=d*n
            for _ in range(abs(r)):
                if r>0:
                    for k in range(N-1,m-1,-1): c[k]-=c[k-m]
                else:
                    for k in range(m,N): c[k]+=c[k-m]
    assert shift==1
    return [0]+c[:N-1]

def run(fam, p, K, Mfac=None):
    (a,b,c),D0,series=SER[fam]; gam=GAM[fam]
    mod=p**K; ctx=flint.fmpz_mod_poly_ctx(mod)
    u=[1,b]
    for n in range(1,p): u.append(((a*n*n+a*n+b)*u[n]-c*n*n*u[n-1])//((n+1)**2))
    H=[comb(2*n,n)*u[n] for n in range(p)]
    while H and H[-1]%p==0: H.pop()
    m=(p-1)//2; M=p**(K-1)*m if Mfac is None else Mfac
    degH=len(H)-1
    N=M*degH+ (p*p if K>1 else 0) + 3*p + 120
    xN=ctx([0]*N+[1])
    T=ctx(tq_series(fam,N))
    one=ctx([1])
    num=T*(one-a*T+c*T*T); den=one-c*T*T
    Xq=num.mul_low(den.mul_low(den,N).inverse_series_trunc(N),N)
    # revert X(q): find Q(x) with X(Q(x)) = x
    Q=ctx([0,1]); dX=Xq.derivative(); prec=2
    x=ctx([0,1])
    while prec<N:
        prec=min(2*prec,N); mp=ctx([0]*prec+[1])
        E=Xq.compose_mod(Q,mp)-x
        Dv=dX.compose_mod(Q,mp)
        Q=(Q-E.mul_low(Dv.inverse_series_trunc(prec),prec)).truncate(prec) if hasattr(Q,'truncate') else Q
    # depleted theta^{-2} h coefficients
    def sig3(n): return sum(k**3 for k in range(1,n+1) if n%k==0)
    psi=[0]*N
    for n in range(1,N):
        if n%p==0: continue
        s=Fr(0)
        for d,cf in gam.items():
            if n%d==0: s+=cf*240*sig3(n//d)
        v=s/Fr(n*n)
        psi[n]=v.numerator*pow(v.denominator,-1,mod)%mod
    Psi=ctx(psi).compose_mod(Q,xN)
    Pp=ctx([1,-4*a,16*c]); s=Pp.sqrt_trunc(N)
    G=Psi.mul_low(s.inverse_series_trunc(N),N)
    HM=ctx(H).pow_trunc(M,N)
    R=G.mul_low(HM,N)
    co=[int(v) for v in R.coeffs()]+[0]*N
    co=co[:N]
    last=max([i for i,v in enumerate(co) if v%mod],default=-1)
    tail_ok = last < N-80
    return co,last,tail_ok,H,M,series,D0,(a,b,c)

def bern_char(n, D):
    Nn=abs(D)
    Bp=flint.fmpq_poly.bernoulli_poly(n)
    tot=flint.fmpq(0)
    from sympy import kronecker_symbol
    for aa in range(1,Nn+1):
        ch=int(kronecker_symbol(D,aa))
        if ch: tot+=ch*Bp(flint.fmpq(aa,Nn))
    return tot*flint.fmpq(Nn)**(n-1)

def Lp3(D,p,K):
    """L_p(3, chi_D omega^{-1}) mod p^K via n = -2 mod p^(K+1), n = -1 mod p-1 (Kummer congruences)."""
    from sympy import kronecker_symbol
    from sympy.ntheory.modular import crt
    P=p**(K+1)
    n=int(crt([P,p-1],[(-2)%P,(-1)%(p-1)])[0])
    while n<=2: n+=P*(p-1)
    chi=int(kronecker_symbol(D,p))
    val=-(1-flint.fmpq(chi)*flint.fmpq(p)**(n-1))*bern_char(n,D)/n
    return val

def Lp2(D,p,K):
    """L_p(2, chi_D omega^{-1}) mod p^K, from Washington, Thm 5.11, with F = |D| p:
    L_p(2, chi_D omega^{-1}) = (1/F) sum_{a<=F, p not | a} (chi_D(a)/a) sum_j (-1)^j B_j (F/a)^j."""
    from sympy import kronecker_symbol
    F=abs(D)*p; J=K+6
    B=[flint.fmpq.bernoulli(j) for j in range(J)]
    tot=flint.fmpq(0)
    for a in range(1,F+1):
        if a%p==0: continue
        ch=int(kronecker_symbol(D,a))
        if not ch: continue
        u=flint.fmpq(F,a); inner=flint.fmpq(0); pw=flint.fmpq(1)
        for j in range(J):
            inner+=(-1)**j*B[j]*pw; pw*=u
        tot+=flint.fmpq(ch,a)*inner
    return tot/F

def red(q,mod):
    if isinstance(q,Fr): return q.numerator*pow(q.denominator,-1,mod)%mod
    q=flint.fmpq(q); return int(q.p)*pow(int(q.q),-1,mod)%mod

if __name__=='__main__':
    fam=sys.argv[1]; K=int(sys.argv[2])
    from sympy import kronecker_symbol
    for p in [int(v) for v in sys.argv[3:]]:
        co,last,ok,H,M,series,D0,(a,b,c)=run(fam,p,K)
        mod=p**K
        Lcache={}
        out=[]
        for sdat in series:
            zs,A,B,cc=sdat[:4]; D=sdat[4] if len(sdat)>4 else D0
            z=Fr(zs); cz=Fr(cc); Pz=1-4*a*z+16*c*z*z
            if any(qq.numerator%p==0 or qq.denominator%p==0 for qq in (z,Pz,cz,Fr(A),Fr(B))): out.append(None); continue
            zp=z.numerator*pow(z.denominator,-1,mod)%mod
            Hz=sum(h*pow(zp,i,mod) for i,h in enumerate(H))%mod
            if Hz%p==0: out.append('ss'); continue
            Rz=sum(co[i]*pow(zp,i,mod) for i in range(last+1))%mod
            V=(-2*b*zp*B*Rz*pow(pow(Hz,M,mod),-1,mod))%mod
            if D not in Lcache:
                k=p-2; Lc=-bern_char(k,D)/k
                chiD=int(kronecker_symbol(D,p))
                Lcache[D]=(red(Lc,mod), red(Lp2(D,p,K)*(1-chiD*p),mod))
            Lc,Lk=Lcache[D]
            czr=red(cz,mod)
            r1=V*pow(czr*Lc%mod,-1,mod)%mod if (czr*Lc)%p else None
            r2=V*pow(czr*Lk%mod,-1,mod)%mod if (czr*Lk)%p else None
            Pchi=int(kronecker_symbol(Pz.numerator*Pz.denominator,p))
            out.append({'z':zs,'D':D,'V/(cL(3-p))':r1,'V/((1-chi_D(p)p) c L_p(2))':r2,'(P(z)/p)':Pchi,'chi_D(p)':int(kronecker_symbol(D,p))})
        print(fam,'p=',p,'K=',K,'M=',M,'tail ok' if ok else 'TAIL NOT ZERO','deg R=',last,flush=True)
        for o in out: print('   ',o)
