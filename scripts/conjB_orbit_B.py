"""For each Eisenstein series: (a) the subgroup B of the normalizer of Gamma_0(N) (words in W_e, T_{j/h}) preserving x(t(tau)),
with the character chi(gamma) = sqrtP(gamma tau)/sqrtP(tau) and h|gamma = chi(gamma) h; (b) the Galois orbit of the CM point
x~ over K (Shimura reciprocity: sigma_a acts on all lattices <1/d,tau> by abar), closed under split primes p<PMAX;
(c) check that every orbit point has the same tuple (j(<1/d,tau>))_{d|N} as some gamma x~, gamma in B."""
import os, sys, itertools, math
exec(open(''+__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'conjB_galois_Dh.py')+'').read().split("st=json.load(open(os.path.join(HERE,'..','data','anomalous','p3_status.json')))\nonly")[0])
exec(open(''+__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'conjB_normgrp.py')+'').read().split("for fam,(N,gam,r,hh) in FAM.items():")[0].replace("mp.dps=30","mp.dps=40"))
from mpmath import kleinj
import sympy
PMAX=int(os.environ.get('PMAX','120'))
def jkey(w):
    w=reduceH(w); v=kleinj(w)*1728; mg=abs(v)
    return (round(float(re(v)/mg),9), round(float(im(v)/mg),9), round(float(mp.log(mg)),7))
st=json.load(open(os.path.join(HERE,'..','data','anomalous','p3_status.json')))
only=set(x for x in os.environ.get('ONLY','').split(',') if x)
Bcache={}
def Bgroup(key):
    if key in Bcache: return Bcache[key]
    N,gam,r,hh=FAM[key]; a,b,c=key
    X=lambda tau: (lambda t: t*(1-a*t+c*t*t)/(1-c*t*t)**2)(etaq(r,tau))
    Pt=lambda tau: (lambda t: (1-2*a*t+6*c*t*t-2*a*c*t**3+c*c*t**4)/(1-c*t*t)**2)(etaq(r,tau))
    gens={}
    for e in [d for d in range(2,N+1) if N%d==0 and math.gcd(d,N//d)==1]: gens['W%d'%e]=AL(e,N)
    for j in range(1,hh): gens['T%d/%d'%(j,hh)]=(F(1),F(j,hh),F(0),F(1))
    tau0=mpc('0.1371','0.5113'); X0=X(tau0); P0=Pt(tau0)
    seen={}; B=[]
    for L in range(0,5):
        for w in itertools.product(list(gens),repeat=L):
            g=(F(1),F(0),F(0),F(1))
            for nm in w: g=mul(g,gens[nm])
            t1=act(g,tau0)
            k=(mp.nstr(kleinj(t1),12),mp.nstr(kleinj(N*t1),12))
            if k in seen: continue
            seen[k]=1
            if abs(X(t1)/X0-1)<1e-25:
                B.append((g,int(mp.nint(re(Pt(t1)/P0))),'.'.join(w) or 'id'))
    Bcache[key]=B; return B
for e0 in st:
    d=json.load(open(os.path.join(HERE,'..','data','anomalous',e0['src']))); r=[x for x in (d if isinstance(d,list) else d.values()) if x.get('i')==e0['i']][0]
    key=key_of(r['fam'])
    if not key: continue
    if only and str(e0['i']) not in only: continue
    a,b,c=key; N=LEV[key]; z=Fr(r['z']); zz=mpf(z.numerator)/z.denominator
    t0,q0,tau=tau_z(a,b,c,zz)
    x0=Q(float(re(tau))).limit_denominator(60); y2=Q(float(im(tau)**2)).limit_denominator(100000)
    m=-(y2.numerator*y2.denominator); DKs=-core(abs(m))
    s=y2/(-DKs); sn=math.isqrt(s.numerator); sd=math.isqrt(s.denominator); assert sn*sn==s.numerator and sd*sd==s.denominator; s=Q(sn,sd)
    sD=mp.sqrt(mpf(DKs)); TAU=(x0,s); assert abs(tocomplex(TAU,sD)-tau)<1e-25
    divs=sympy.divisors(N)
    def key_lat(ideal):
        out=[]
        for dd in divs:
            L=[(Q(1,dd),Q(0)),TAU]
            vecs=[mulK(g,l,DKs) for g in ideal for l in L]
            e1,e2=hnf2(vecs); w=tocomplex(e2,sD)/tocomplex(e1,sD)
            if im(w)<0: w=-w
            out.append(jkey(w))
        return tuple(out)
    def key_tau(tc):
        return tuple(jkey(dd*tc) for dd in divs)
    B=Bgroup(key)
    Bkeys={}
    for g,chi,nm in B: Bkeys.setdefault(key_tau(act(g,tau)),[]).append((nm,chi))
    Fc=2*int(N)*int(math.lcm(x0.denominator,s.denominator,s.numerator))*12
    fK=DKs if DKs%4==1 else 4*DKs
    Pz=Fr(1)-4*a*z+16*c*z*z; Dr=core(int(Pz.numerator*Pz.denominator)); fr=Dr if Dr%4==1 else 4*Dr
    def nrm(x): return x[0]*x[0]-DKs*x[1]*x[1]
    def ip(x,y): return x[0]*y[0]-DKs*x[1]*y[1]
    def divK(x,y):
        n=nrm(y); yc=(y[0],-y[1]); m=mulK(x,yc,DKs); return (m[0]/n,m[1]/n)
    def gauss(e1,e2):
        while True:
            if nrm(e2)<nrm(e1): e1,e2=e2,e1
            mu=ip(e1,e2)/nrm(e1); k=round(mu)
            if k==0: return e1,e2
            e2=(e2[0]-k*e1[0],e2[1]-k*e1[1])
    def normalize(lats):
        e1,e2=gauss(*lats[0]); out=[]
        for L in lats:
            out.append([divK(v,e1) for v in L])
        return out
    def lkey(lats):
        out=[]
        for L in lats:
            e1,e2=hnf2(L); w=tocomplex(e2,sD)/tocomplex(e1,sD)
            if im(w)<0: w=-w
            out.append(jkey(w))
        return tuple(out)
    lat0=[list(hnf2([(Q(1,dd),Q(0)),TAU])) for dd in divs]
    lat0=normalize(lat0)
    orbit={lkey(lat0):(lat0,1)}
    primes=[p for p in sympy.primerange(5,PMAX) if N%p and Fc%p and sympy.kronecker_symbol(fK,p)==1]
    frontier=list(orbit.items())
    while frontier:
        nf=[]
        for k,(lats,chiacc) in frontier:
            for p in primes:
                bb=[u for u in range(p) if (u*u-Fc*Fc*DKs)%p==0][0]
                abar=[mulK(g,bs,DKs) for g in ((Q(p),Q(0)),(Q(bb),Q(-Fc))) for bs in ((Q(1),Q(0)),(Q(0),Q(Fc)))]
                new=[list(hnf2([mulK(x,y,DKs) for x in L for y in abar])) for L in lats]
                new=normalize(new)
                kk=lkey(new)
                if kk not in orbit:
                    orbit[kk]=(new,chiacc*(int(sympy.kronecker_symbol(fr,p)) if Dr!=1 else 1)); nf.append((kk,orbit[kk]))
        frontier=nf
        if len(orbit)>400: break
    assert lkey(lat0)==key_tau(tau), 'identity key mismatch'
    ok=True; chis_ok=True
    for kk,(J,chiacc) in orbit.items():
        if kk not in Bkeys: ok=False
        else:
            if all(ch!=chiacc for _,ch in Bkeys[kk]): chis_ok=False
    print(e0['i'],r['fam'],r['z'],'|B|=%d'%len(B),'orbit=%d'%len(orbit),'orbit in B.x:',ok,'chi(gamma)=chi_real(sigma):',chis_ok,flush=True)
