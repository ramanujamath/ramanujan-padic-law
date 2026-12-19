import itertools, math
from fractions import Fraction as F
from mpmath import mp, mpf, mpc, exp, pi, qp, kleinj, sqrt
mp.dps=30
def eta(tau): q=exp(2j*pi*tau); return exp(2j*pi*tau/24)*qp(q)
def etaq(r,tau):
    v=1
    for d,e in r.items(): v*=eta(d*tau)**e
    return v
def E4(tau):
    q=exp(2j*pi*tau); s=mpf(1); n=1
    while True:
        term=240*sum(k**3 for k in range(1,n+1) if n%k==0)*q**n; s+=term; n+=1
        if abs(term)<mpf(10)**-28 and n>3: return s
FAM={(17,6,72):(12,{1:'-1/24',2:'7/12',3:'3/8',4:'-2/3',6:'-21/4',12:'6'},{1:5,2:-14,3:1,4:5,6:2,12:1},2),
 (9,3,27):(36,{1:'-1/40',2:'9/20',3:'21/20',4:'-2/5',6:'-189/10',9:'-81/40',12:'84/5',18:'729/20',36:'-162/5'},{1:3,2:-9,4:3,9:-3,18:9,36:-3},6),
 (54,21,729):(12,{1:'-1/10',2:'9/5',3:'-9/10',4:'-8/5',6:'81/5',12:'-72/5'},{1:12,2:-36,3:-12,4:12,6:36,12:-12},2),
 (12,4,32):(8,{1:'-1/30',2:'11/30',4:'-22/15',8:'32/15'},{1:4,2:-10,4:2,8:4},2),
 (10,3,9):(6,{1:'-1/30',2:'2/15',3:'-3/10',6:'6/5'},{1:4,2:-8,3:-4,6:8},1),
 (32,12,256):(4,{1:'-1/15',2:'16/15'},{1:8,2:-24,4:16},2)}
def AL(e,N):
    M=N//e
    def eg(x,y):
        if y==0: return (x,1,0)
        g,s,t=eg(y,x%y); return (g,t,s-(x//y)*t)
    for c in range(1,50):
        if math.gcd(e,M*c)==1:
            _,d,mb=eg(e,M*c); return (F(e),F(-mb),F(N*c),F(e*d))
def act(g,tau):
    a,b,c,d=[mpf(x.numerator)/x.denominator for x in g]; return (a*tau+b)/(c*tau+d)
def mul(g,h):
    a,b,c,d=g; e,f,gg,hh=h; return (a*e+b*gg,a*f+b*hh,c*e+d*gg,c*f+d*hh)
for fam,(N,gam,r,hh) in FAM.items():
    a,b,c=fam
    X=lambda tau: (lambda t: t*(1-a*t+c*t*t)/(1-c*t*t)**2)(etaq(r,tau))
    Pt=lambda tau: (lambda t: (1-2*a*t+6*c*t*t-2*a*c*t**3+c*c*t**4)/(1-c*t*t)**2)(etaq(r,tau))
    hf=lambda tau: sum(mpf(F(v).numerator)/F(v).denominator*E4(d*tau) for d,v in gam.items())
    gens={}
    for e in [d for d in range(2,N+1) if N%d==0 and math.gcd(d,N//d)==1]: gens['W%d'%e]=AL(e,N)
    for j in range(1,hh): gens['T%d/%d'%(j,hh)]=(F(1),F(j,hh),F(0),F(1))
    tau0=mpc('0.1371','0.5113'); X0=X(tau0); P0=Pt(tau0); h0=hf(tau0)
    seen={}
    for L in range(0,4):
        for w in itertools.product(list(gens),repeat=L):
            g=(F(1),F(0),F(0),F(1))
            for nm in w: g=mul(g,gens[nm])
            t1=act(g,tau0)
            key=(mp.nstr(kleinj(t1),10),mp.nstr(kleinj(N*t1),10))
            if key in seen: continue
            seen[key]=w
            if abs(X(t1)/X0-1)<1e-20:
                aa,bb,cc,dd=g; det=aa*dd-bb*cc
                cpl=(mpf(cc.numerator)/cc.denominator*tau0+mpf(dd.numerator)/dd.denominator)
                hrat=hf(t1)*mpf(det.numerator/det.denominator)**2/cpl**4/h0
                print(fam,'x-invariant:','.'.join(w) or 'id','sqrtP ratio',mp.nstr(Pt(t1)/P0,6),'h|g/h',mp.nstr(hrat,6))
    print(fam,'distinct elements of normalizer mod Gamma0(N) found:',len(seen),flush=True)
