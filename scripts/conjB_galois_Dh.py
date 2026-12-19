"""(Gen_z) as a Galois law (rem:eisLstatus (1')): for each Eisenstein series of the eight C-families, generate the Galois orbit of the
CM point x_z on X_0(N) over K by Shimura reciprocity (all lattices <1/d, tau_z>, d | N, multiplied by abar for split primes p < PMAX,
ideals taken in the order Z[F sqrt(D_K)] so that they are prime to every conductor), and check
    D_h(sigma x_z) = chi_real(sigma) D_h(x_z),   D_h = 240 sum_d beta_d G(d tau),
at every point of the orbit, with chi_real(sigma_p) = (D_real/p).  Usage: ONLY=i1,i2,.. python3 scripts/conjB_galois_Dh.py"""
import os, sys, json, math
sys.argv=[sys.argv[0]]
HERE=os.path.dirname(os.path.abspath(__file__))
src=open(os.path.join(HERE,'conjB_eisenstein_c.py')).read().split("import os\nROOT=")[0]
exec(src)
exec(open(os.path.join(HERE,'conjB_genus_W_all.py')).read().split("st=json.load")[0].split("pari=cypari2.Pari()")[1])
import sympy
from fractions import Fraction as Q
from mpmath import kleinj
mp.dps=40
PMAX=int(os.environ.get('PMAX','120'))
def core(n): return int(sympy.ntheory.factor_.core(n))
def hnf2(vecs):
    den=1
    for u,v in vecs: den=math.lcm(den,u.denominator,v.denominator)
    rows=[[int(u*den),int(v*den)] for u,v in vecs]
    rows=[r for r in rows if any(r)]
    while sum(1 for r in rows if r[1]!=0)>1:
        rows.sort(key=lambda r: abs(r[1]) if r[1] else 10**100)
        piv=rows[0]
        for r in rows[1:]:
            if r[1]:
                q=r[1]//piv[1]; r[0]-=q*piv[0]; r[1]-=q*piv[1]
        rows=[r for r in rows if any(r)]
    piv=[r for r in rows if r[1]!=0][0]; g=0
    for r in rows:
        if r[1]==0: g=math.gcd(g,r[0])
    return [(Q(piv[0],den),Q(piv[1],den)),(Q(g,den),Q(0))]
def mulK(x,y,D): return (x[0]*y[0]+x[1]*y[1]*D, x[0]*y[1]+x[1]*y[0])
def reduceH(t):
    for _ in range(500):
        t=t-mp.nint(re(t))
        if abs(t)<1: t=-1/t
        else: break
    return t
st=json.load(open(os.path.join(HERE,'..','data','anomalous','p3_status.json')))
only=set(x for x in os.environ.get('ONLY','').split(',') if x)
def galois_orbit(e0):
    if 'src' not in e0: return None
    d=json.load(open(os.path.join(HERE,'..','data','anomalous',e0['src']))); r=[x for x in (d if isinstance(d,list) else d.values()) if x.get('i')==e0['i']][0]
    key=key_of(r['fam'])
    if not key or (only and str(e0['i']) not in only): return None
    a,b,c=key; N=LEV[key]; z=Fr(r['z']); zz=mpf(z.numerator)/z.denominator
    t0,q0,tau=tau_z(a,b,c,zz)
    x0=Q(float(re(tau))).limit_denominator(60); y2=Q(float(im(tau)**2)).limit_denominator(100000)
    DK=-core(y2.numerator*y2.denominator)
    s=y2/(-DK); sn=math.isqrt(s.numerator); sd=math.isqrt(s.denominator); assert sn*sn==s.numerator and sd*sd==s.denominator; s=Q(sn,sd)
    sD=mp.sqrt(mpf(DK)); TAU=(x0,s)
    toC=lambda e: mpf(e[0].numerator)/e[0].denominator+mpf(e[1].numerator)/e[1].denominator*sD
    assert abs(toC(TAU)-tau)<1e-25
    gam={dd:sympy.Rational(v) for dd,v in GAM[key].items()}; beta={dd:mpf(int(v.p))/int(v.q)/dd**2 for dd,v in gam.items()}
    divs=sorted(set(sympy.divisors(N))|set(beta))
    nrm=lambda x: x[0]*x[0]-DK*x[1]*x[1]; ip=lambda x,y: x[0]*y[0]-DK*x[1]*y[1]
    def divK(x,y):
        n=nrm(y); m=mulK(x,(y[0],-y[1]),DK); return (m[0]/n,m[1]/n)
    def gauss(e1,e2):
        while True:
            if nrm(e2)<nrm(e1): e1,e2=e2,e1
            k=round(ip(e1,e2)/nrm(e1))
            if k==0: return e1,e2
            e2=(e2[0]-k*e1[0],e2[1]-k*e1[1])
    def normalize(lats):
        e1,_=gauss(*lats[divs[0]]); return {dd:[divK(v,e1) for v in L] for dd,L in lats.items()}
    def taus(lats):
        out={}
        for dd,L in lats.items():
            e1,e2=hnf2(L); w=toC(e2)/toC(e1)
            out[dd]=reduceH(w if im(w)>0 else -w)
        return out
    def key_of_lats(T):
        out=[]
        for dd in divs:
            v=kleinj(T[dd])*1728; mg=abs(v); out.append((round(float(re(v)/mg),9),round(float(im(v)/mg),9),round(float(mp.log(mg)),7)))
        return tuple(out)
    def Dh(T): return 240*sum(bt*Eser(T[dd]) for dd,bt in beta.items())
    lat0=normalize({dd:list(hnf2([(Q(1,dd),Q(0)),TAU])) for dd in divs})
    T0=taus(lat0); D0=Dh(T0)
    Fc=2*N*math.lcm(x0.denominator,s.denominator,s.numerator)*12
    fK=DK if DK%4==1 else 4*DK
    Pz=Fr(1)-4*a*z+16*c*z*z; Dr=core(int(Pz.numerator*Pz.denominator)); fr=Dr if Dr%4==1 else 4*Dr
    primes=[p for p in sympy.primerange(5,PMAX) if N%p and Fc%p and sympy.kronecker_symbol(fK,p)==1]
    orbit={key_of_lats(T0):(lat0,1,T0)}; frontier=list(orbit.values())
    while frontier:
        nf=[]
        for lats,chi,_ in frontier:
            for p in primes:
                bb=[u for u in range(p) if (u*u-Fc*Fc*DK)%p==0][0]
                abar=[mulK(g,bs,DK) for g in ((Q(p),Q(0)),(Q(bb),Q(-Fc))) for bs in ((Q(1),Q(0)),(Q(0),Q(Fc)))]
                new=normalize({dd:list(hnf2([mulK(x,y,DK) for x in L for y in abar])) for dd,L in lats.items()})
                T=taus(new); kk=key_of_lats(T)
                if kk not in orbit:
                    orbit[kk]=(new,chi*(int(sympy.kronecker_symbol(fr,p)) if Dr!=1 else 1),T); nf.append(orbit[kk])
        frontier=nf
        if len(orbit)>200: break
    err=max(abs(Dh(T)-ch*D0)/abs(D0) for _,ch,T in orbit.values())
    return dict(r=r,orbit=orbit,tau=tau,divs=divs,err=err,Dh=Dh,taus=taus)

if __name__=='__main__':
    for e0 in st:
        res=galois_orbit(e0)
        if res: print(e0['i'],res['r']['fam'],res['r']['z'],'orbit',len(res['orbit']),'max rel. error of (*)',mp.nstr(res['err'],3),flush=True)
