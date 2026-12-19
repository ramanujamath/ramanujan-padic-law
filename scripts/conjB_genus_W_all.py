"""Genus constants for thm:eisL extended to all C-families with E4-type h (2026-12-19):
W = D_h(tau_z) pi^2 / (L(2,chi_D) L(2,chi_real)) and the class groups of the forms of d*tau_z, d | N, for the series of
L8, (10,3,9), (17,6,72), L9, Leg32, Leg54, and 6A (7,2,-8), L5 (11,3,-1).  The E4(d tau+1/2) translate of L9 is rewritten as -E4(d tau)+18E4(2d tau)-16E4(4d tau)."""
import os, sys, json, math
sys.argv=[sys.argv[0]]
HERE=os.path.dirname(os.path.abspath(__file__))
src=open(os.path.join(HERE,'conjB_eisenstein_c.py')).read().split("import os\nROOT=")[0]
exec(src)
import sympy, cypari2
from mpmath import identify
from fractions import Fraction as _F
pari=cypari2.Pari()
mp.dps=40
GAM={(12,4,32):{1:'-1/30',2:'11/30',4:'-22/15',8:'32/15'},(10,3,9):{1:'-1/30',2:'2/15',3:'-3/10',6:'6/5'},
 (17,6,72):{1:'-1/24',2:'7/12',3:'3/8',4:'-2/3',6:'-21/4',12:'6'},
 (9,3,27):{1:'-1/40',2:'9/20',3:'21/20',4:'-2/5',6:'-189/10',9:'-81/40',12:'84/5',18:'729/20',36:'-162/5'},
 (32,12,256):{1:'-1/15',2:'16/15'},(7,2,-8):{1:'-1/40',2:'-1/10',3:'9/40',6:'9/10'},(11,3,-1):{1:'-1/24',5:'25/24'},(54,21,729):{1:'-1/10',2:'9/5',3:'-9/10',4:'-8/5',6:'81/5',12:'-72/5'}}
LEV={(12,4,32):8,(10,3,9):6,(17,6,72):12,(9,3,27):36,(32,12,256):4,(54,21,729):12,(7,2,-8):6,(11,3,-1):5}
def key_of(fam):
    nums=list(map(int,__import__('re').findall(r'-?\d+',fam[fam.index('('):].split(')')[0]))) if '(' in fam else None
    return tuple(nums) if nums and tuple(nums) in GAM else None
st=json.load(open(os.path.join(HERE,'..','data','anomalous','p3_status.json')))
only=set(sys.argv[1:])
for e0 in st:
    d=json.load(open(os.path.join(HERE,'..','data','anomalous',e0['src']))); r=[x for x in (d if isinstance(d,list) else d.values()) if x.get('i')==e0['i']][0]
    key=key_of(r['fam'])
    if not key: continue
    a,b,c=key; z=Fr(r['z']); zz=mpf(z.numerator)/z.denominator
    t0,q0,tau=tau_z(a,b,c,zz)
    gam={dd:sympy.Rational(v) for dd,v in GAM[key].items()}
    Dh=240*sum(mpf(int(v.p))/int(v.q)/dd**2*Eser(dd*tau) for dd,v in gam.items())
    Pz=Fr(1)-4*a*z+16*c*z*z
    core=int(sympy.ntheory.factor_.core(int(Pz.numerator*Pz.denominator)))
    Dr=1 if core==1 else (core if core%4==1 else 4*core)
    Lr=zeta(2) if Dr==1 else L2(Dr)
    W=Dh*pi**2/(L2(r['D'])*Lr)
    sP=sqrt(mpf(Pz.numerator)/Pz.denominator)
    cc=-2*b*zz*r['B']*Dh/(sP*L2(r['D']))
    x0=_F(float(re(tau))).limit_denominator(60); y2=_F(float(im(tau)**2)).limit_denominator(100000)
    cls=[]
    for dd in sorted(set(dd for dd in sympy.divisors(LEV[key]))):
        X=dd*x0; Y2=dd*dd*y2; aa,bb,c_=_F(1),-2*X,X*X+Y2
        Lc=math.lcm(aa.denominator,bb.denominator,c_.denominator); A_,B_,C_=int(aa*Lc),int(bb*Lc),int(c_*Lc)
        g=math.gcd(math.gcd(A_,B_),C_); A_,B_,C_=A_//g,B_//g,C_//g; Dd=B_*B_-4*A_*C_
        cyc=pari(f'quadclassunit({Dd}).cyc'); el2=all(int(x)==2 for x in cyc)
        cls.append((dd,Dd,str(cyc),el2))
    Wid=identify(W,['sqrt(%d)'%abs(Dr)]) if Dr!=1 else identify(W)
    print(e0['i'],r['fam'],r['z'],'D=%d'%r['D'],'D_real=%d'%Dr,'tau=%s'%mp.nstr(tau,12),'W=',Wid,'c=',identify(cc),'fit=',r.get('fit',{}).get('L') if isinstance(r.get('fit'),dict) else '',
          'elem2:',all(x[3] for x in cls),'classgroups',[(x[0],x[1],x[2]) for x in cls],flush=True)
