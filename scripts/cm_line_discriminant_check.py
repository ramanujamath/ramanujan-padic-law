"""Checks that D * D_K * a(z) is a square for the C-family series pulled back from a good family:
D_K is read off the CM point tau = log q(w0)/(2 pi i) of the good family at the point w0 over z.
Used for the value lambda_p = (D_K/p)(a(z)/p) p of Theorem thm:FrobC.  Usage: python3 scripts/cm_line_discriminant_check.py"""
import mpmath as mp
mp.mp.dps=40
def frob(a,b,c,w,N=400):
    # (n+1)^3 g_{n+1} = (2n+1)(a n^2+a n+b) g_n - n(c n^2) g_{n-1}, deformed n->n+v, dual numbers (val,der)
    g=[(mp.mpf(1),mp.mpf(0))]; gm=(mp.mpf(0),mp.mpf(0))
    def mul(x,y): return (x[0]*y[0], x[0]*y[1]+x[1]*y[0])
    def add(x,y): return (x[0]+y[0],x[1]+y[1])
    def inv(x): return (1/x[0], -x[1]/x[0]**2)
    for n in range(N):
        nv=(mp.mpf(n),mp.mpf(1))
        t1=mul((2*n+1,2),add(mul((a,0),mul(nv,nv)),add(mul((a,0),nv),(b,0))))
        t2=mul(nv,mul((c,0),mul(nv,nv)))
        num=add(mul(t1,g[-1]),mul((-t2[0],-t2[1]),gm))
        n1=(mp.mpf(n+1),mp.mpf(1)); den=mul(n1,mul(n1,n1))
        gm=g[-1]; g.append(mul(num,inv(den)))
    y0=sum(gi[0]*w**i for i,gi in enumerate(g)); y1p=sum(gi[1]*w**i for i,gi in enumerate(g))
    return y0, y0*mp.log(w)+y1p
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp, sympy as sp
from fractions import Fraction as Fr
from anomalous_catalogue import SERIES
mp.mp.dps=30
W=sp.symbols('w')
route={'6A (7,2,-8)':((17,5,1),(1-W)**2,1),'(10,3,9)':((17,5,1),(1+W)**2,1),'(17,6,72)':((17,5,1),1-34*W+W**2,-1),
 'L5 (11,3,-1)':((11,5,125),1-22*W+125*W**2,-1),'L8 (12,4,32)':((12,4,16),(1+4*W)**2,1),'L9 (9,3,27)':((9,3,-27),1-18*W-27*W**2,-1)}
trip={'6A (7,2,-8)':(7,2,-8),'(10,3,9)':(10,3,9),'(17,6,72)':(17,6,72),'L5 (11,3,-1)':(11,3,-1),'L8 (12,4,32)':(12,4,32),'L9 (9,3,27)':(9,3,27)}
def sqf(r):
    r=sp.Rational(r); n=r.p*r.q; return sp.sign(n)*sp.prod([q**(e%2) for q,e in sp.factorint(abs(n)).items()])
ok=bad=skip=0
for i,(fam,z,A,B,D) in enumerate(SERIES):
    if fam not in route: continue
    (ga,gb,gc),Q,s=route[fam]; a,b,c=trip[fam]
    zz=sp.Rational(z.numerator,z.denominator)
    roots=sp.Poly(sp.expand(s*W-zz*Q),W).nroots(n=30)
    w0=min(roots,key=lambda r:abs(complex(r)))
    w0=mp.mpc(complex(w0)); 
    y0,y1=frob(ga,gb,gc,w0,N=1500)
    tau=y1/(2j*mp.pi*y0)
    from fractions import Fraction as F
    def rid(x):
        f=F(str(mp.nstr(x,25))).limit_denominator(5000)
        return f if abs(x-mp.mpf(f.numerator)/f.denominator)<mp.mpf(10)**-15 else None
    re=rid(tau.real); im2=rid(tau.imag**2)
    az=1-4*a*zz+16*c*zz**2
    pred=sqf(D*az)
    if re is None or im2 is None: print(i,fam,z,'no id',tau); skip+=1; continue
    s_=sp.Rational(im2.numerator,im2.denominator); dk=sqf(-s_)
    st=(dk==pred); ok+=st; bad+=(not st)
    print(i,fam,z,'tau=',re,'+i sqrt(',im2,') sqf(-s)=',dk,' sqf(D a(z))=',pred, 'OK' if st else 'MISMATCH')
print('ok',ok,'bad',bad,'skip',skip)
