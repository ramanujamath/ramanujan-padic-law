"""Exact genus constants W (lem:genusW) from prop:descent.  By the Galois law (*), averaging over the Galois orbit of the CM point gives
   D_h(x_z) = sum_d 240 beta_d |Delta_d|/(16 pi^2) (chi_real(C_d)/h_d) sum_{C in Cl(O_d)} chi_real(C) Z_C(2),  C_d the class of <1,d tau_z>,
where Delta_d is the discriminant of the lattice <1, d tau_z>, Z_C the Epstein zeta function of the class C, and a d contributes only if
chi_real is a genus character of O_d.  For a genus character attached to Delta_d = D_1 D_2,
   sum_C chi(C) Z_C(s) = w_d L(s,chi_{d_1}) L(s,chi_{d_2}) prod_{p | f} E_p(p^{-s})
(d_i the fundamental discriminants), with the local polynomials E_p computed here exactly from representation numbers of p^k.
Hence W = D_h pi^2/(L(2,chi_D) L(2,chi_real)) = sum_d 15 beta_d |Delta_d| chi_real(C_d) (w_d/h_d) prod_p E_p(1/p^2), a rational number."""
import os, sys, json, math
from fractions import Fraction as Q
import sympy
HERE=os.path.dirname(os.path.abspath(__file__))
sys.argv=[sys.argv[0]]
src=open(os.path.join(HERE,'conjB_eisenstein_c.py')).read().split("import os\nROOT=")[0]
exec(src)
exec(open(os.path.join(HERE,'conjB_genus_W_all.py')).read().split("st=json.load")[0].split("pari=cypari2.Pari()")[1])
def core(n): return int(sympy.ntheory.factor_.core(n))
def fund(D):
    s=1 if D>0 else -1; c=core(abs(D))*s
    return c if c%4==1 else 4*c
def kr(D,n): return int(sympy.kronecker_symbol(D,n))
def reduced_forms(D):
    out=[]; a=1
    while 3*a*a<=-D:
        for b in range(-a+1,a+1):
            if (b-D)%2: continue
            if (b*b-D)%(4*a): continue
            c=(b*b-D)//(4*a)
            if c<a or math.gcd(math.gcd(a,abs(b)),c)!=1: continue
            if (a==c or abs(b)==a) and b<0: continue
            out.append((a,b,c))
        a+=1
    return out
def reps(f,N):
    a,b,c=f; D=b*b-4*a*c; cnt=0
    nmax=int(math.isqrt(4*a*N//(-D)))+1
    for n in range(-nmax,nmax+1):
        # a m^2 + b n m + (c n^2 - N) = 0
        disc=b*b*n*n-4*a*(c*n*n-N)
        if disc<0: continue
        r=math.isqrt(disc)
        if r*r!=disc: continue
        for sg in ((1,-1) if r else (1,)):
            num=-b*n+sg*r
            if num%(2*a)==0: cnt+=1
    return cnt
def genus_value(f,D1,Delta):
    a,b,c=f
    for m in range(1,5000):
        if math.gcd(m,D1*Delta)!=1: continue
        if reps(f,m)>0: return kr(D1,m)
    raise ValueError
st=json.load(open(os.path.join(HERE,'..','data','anomalous','p3_status.json')))
num={}
for line in open(os.path.join(HERE,'..','data','anomalous','outside','conjB_genus_W_all.txt')):
    p=line.split(); 
    if p and p[0].isdigit(): num[int(p[0])]=line
only=set(x for x in os.environ.get('ONLY','').split(',') if x)
for e0 in st:
    if 'src' not in e0: continue
    d=json.load(open(os.path.join(HERE,'..','data','anomalous',e0['src']))); r=[x for x in (d if isinstance(d,list) else d.values()) if x.get('i')==e0['i']][0]
    key=key_of(r['fam'])
    if not key or (only and str(e0['i']) not in only): continue
    a,b,c=key; z=Fr(r['z']); zz=mpf(z.numerator)/z.denominator
    t0,q0,tau=tau_z(a,b,c,zz)
    x0=Q(float(re(tau))).limit_denominator(60); y2=Q(float(im(tau)**2)).limit_denominator(100000)
    DK=-core(y2.numerator*y2.denominator); s2=y2/(-DK)   # tau = x0 + s sqrt(DK), s^2 = s2
    Pz=Fr(1)-4*a*z+16*c*z*z; dr=1 if core(int(Pz.numerator*Pz.denominator))==1 else fund(core(int(Pz.numerator*Pz.denominator)))
    gam={dd:Q(v) for dd,v in GAM[key].items()}
    W=Q(0); info=[]
    for dd,gv in gam.items():
        beta=gv/dd**2
        u=dd*x0; v2=dd*dd*s2
        A_,B_,C_=Q(1),-2*u,u*u-v2*DK
        L=math.lcm(A_.denominator,B_.denominator,C_.denominator); A_,B_,C_=int(A_*L),int(B_*L),int(C_*L)
        g=math.gcd(math.gcd(A_,abs(B_)),abs(C_)); A_,B_,C_=A_//g,B_//g,C_//g
        Delta=B_*B_-4*A_*C_
        dK=fund(Delta); f=math.isqrt(Delta//dK); assert f*f*dK==Delta
        # is chi_real a genus character of discriminant Delta?
        if dr==1: D1=1
        else:
            D1=None
            for k in range(0,8):
                for cand in (dr*k*k,):
                    pass
            # D1 must be a discriminant with fundamental part dr dividing Delta and Delta/D1 a discriminant
            for m2 in sympy.divisors(f):
                cand=dr*m2*m2
                if Delta%cand==0 and (Delta//cand)%4 in (0,1):
                    D1=cand; break
        if D1 is None:
            info.append((dd,Delta,'no contribution')); continue
        D2=Delta//D1; d1=1 if D1==1 else fund(D1); d2=fund(D2)
        forms=reduced_forms(Delta); h=len(forms)
        w=6 if Delta==-3 else 4 if Delta==-4 else 2
        chis=[1 if D1==1 else genus_value(fq,D1,Delta) for fq in forms]
        E=Q(1)
        for p in sympy.primefactors(Delta*D1*D2):
            K=int(math.log(150000)/math.log(p))
            ser=[Q(sum(ch*reps(fq,p**k) for ch,fq in zip(chis,forms)),w) for k in range(K+1)]
            c1=kr(d1,p) if d1!=1 else 1; c2=kr(d2,p)
            # multiply by (1-c1 X)(1-c2 X)
            poly=[ser[k]-(c1+c2)*(ser[k-1] if k>=1 else 0)+c1*c2*(ser[k-2] if k>=2 else 0) for k in range(K+1)]
            deg=max([k for k in range(K+1) if poly[k]!=0]+[0])
            assert deg<K-1, ('E_p not a polynomial within range',p,poly)
            E*=sum(poly[k]*Q(1,p**(2*k)) for k in range(deg+1))
        # the pair (d1,d2) must be (d_real, D) up to order
        pair=sorted([d1,d2]); expect=sorted([dr, fund(r['D']) if r['D']%4 in (0,1) else r['D']])
        chi0=1 if D1==1 else genus_value((A_,B_,C_),D1,Delta)   # chi of the class of <1, d tau_z> itself
        W+=15*beta*abs(Delta)*Q(w,h)*E*chi0
        info.append((dd,Delta,h,'pair ok' if pair==expect else 'pair %s vs %s'%(pair,expect)))
    Dh=240*sum(mpf(int(v.numerator))/int(v.denominator)/dd**2*Eser(dd*tau) for dd,v in gam.items())
    Dr=1 if dr==1 else dr
    Wn=Dh*pi**2/(L2(r['D'])*(zeta(2) if Dr==1 else L2(Dr)))
    rel=abs(Wn-mpf(W.numerator)/W.denominator)/abs(Wn)
    print(e0['i'],r['fam'],r['z'],'W_exact =',W,' rel.err vs numeric D_h: %s'%mp.nstr(rel,3),' |',info,flush=True)
