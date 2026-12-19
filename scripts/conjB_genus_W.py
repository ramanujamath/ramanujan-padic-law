"""Genus constants for thm:eisL (2026-12-19): W = D_h(tau_z) pi^2 / (L(2,chi_D) L(2,chi_real)), chi_real the character of Q(sqrt(P(z))),
for the series of L8 and (10,3,9); also the class groups of the forms of d*tau_z (all elementary 2-groups).  Uses conjB_eisenstein_c.py."""
import os, sys, json
sys.argv=[sys.argv[0]]
HERE=os.path.dirname(os.path.abspath(__file__))
src=open(os.path.join(HERE,'conjB_eisenstein_c.py')).read().split("import os\nROOT=")[0]
exec(src)
import sympy
from mpmath import identify
st=json.load(open(os.path.join(HERE,'..','data','anomalous','p3_status.json')))
fams={(10,3,9):{1:sympy.Rational(-1,30),2:sympy.Rational(2,15),3:sympy.Rational(-3,10),6:sympy.Rational(6,5)},
      (12,4,32):{1:sympy.Rational(-1,30),2:sympy.Rational(11,30),4:sympy.Rational(-22,15),8:sympy.Rational(32,15)}}
for e0 in st:
    d=json.load(open(os.path.join(HERE,'..','data','anomalous',e0['src']))); r=[x for x in (d if isinstance(d,list) else d.values()) if x.get('i')==e0['i']][0]
    fam=r['fam']
    key=(10,3,9) if fam.startswith('(10') else (12,4,32) if fam.startswith('L8') else None
    if not key: continue
    a,b,c=key; z=Fr(r['z']); zz=mpf(z.numerator)/z.denominator
    t0,q0,tau=tau_z(a,b,c,zz)
    Dh=240*sum(mpf(int(bv.p))/int(bv.q)/dd**2*Eser(dd*tau) for dd,bv in fams[key].items())
    Pz=Fr(1)-4*a*z+16*c*z*z
    Dr=int(sympy.ntheory.factor_.core(int(Pz.numerator*Pz.denominator)))
    Dr=Dr if Dr%4==1 else 4*Dr
    Lr=zeta(2) if Dr==1 else L2(Dr)
    W=Dh*pi**2/(L2(r['D'])*Lr)
    cc=-2*b*zz*r['B']*Dh/(sqrt(mpf(Pz.numerator)/Pz.denominator)*L2(r['D']))
    import cypari2, math
    pari=cypari2.Pari()
    from fractions import Fraction as _F
    x0=_F(0) if z>0 else _F(1,2); y2=_F(float(im(tau))**2).limit_denominator(5000)
    cls=[]
    for dd in fams[key]:
        X=dd*x0; Y2=dd*dd*y2; aa,bb,cc_=_F(1),-2*X,X*X+Y2
        Lc=math.lcm(aa.denominator,bb.denominator,cc_.denominator); A_,B_,C_=int(aa*Lc),int(bb*Lc),int(cc_*Lc)
        g=math.gcd(math.gcd(A_,B_),C_); A_,B_,C_=A_//g,B_//g,C_//g; Dd=B_*B_-4*A_*C_
        cls.append((dd,Dd,str(pari(f'quadclassunit({Dd}).cyc'))))
    print(e0['i'],fam,r['z'],'classgroups',cls,'D=%d'%r['D'],'D_real=%d'%Dr,'W=',identify(W,['sqrt(%d)'%abs(Dr)]) if Dr!=1 else identify(W),'c=',identify(cc))
