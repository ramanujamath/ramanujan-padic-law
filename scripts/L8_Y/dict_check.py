"""Check: p-adic Y == image of archimedean Y_inf under log l -> q_p(l), pi^2 -> 0,
Li_2(t) -> Lam_p(t) = (Li2fin(t) + (t/2) q_p(|t|)^2)/(1-t), plus an L-value term; compare the
L-value term with eta_p * R'(0), R(w) = sum_{k<p} (A+B(k+w)) r_k(w) z^k."""
import sys; sys.path.insert(0,'.')
from y_modp import *
from fractions import Fraction as Fr
from sympy import primerange
def q(l,p): return (pow(l,p-1,p*p)-1)//p % p
def qr(t,p):
    t=abs(Fr(t)); return ((pow(t.numerator,p-1,p*p)-1)//p-(pow(t.denominator,p-1,p*p)-1)//p)%p
def Li2(t,p):
    tt=md(t,p); s=0; tk=1
    for k in range(1,p):
        tk=tk*tt%p; s+=tk*pow(k*k,-1,p)
    return s%p
def Lam(t,p): t=Fr(t); return (Li2(t,p)+md(t/2,p)*qr(t,p)**2)*pow(md(1-t,p),-1,p)%p
# archimedean laws (found by PSLQ, arch_pslq3.py): dict of terms
F=Fr
ARCH={'1/64':{'L2':F(1),'L2L2':F(-1,4)},
 '-1/128':{'L2':F(4),'L2L2':F(-2)},
 '-1/768':{'L2':F(-12),'L3':F(12),'L2L2':F(9),'L2L3':F(6),'L3L3':F(-3),'Li2(-2)':F(24)},
 '1/1600':{'L2':F(-75),'L5':F(50),'L2L2':F(75,4),'L2L5':F(75),'L5L5':F(-25),'Li2(-4)':F(50)},
 '-1/156800':{'L2':F(24500,3),'L5':F(-4900),'L7':F(4900,3),'L2L2':F(-2450,3),'L2L5':F(-14700),'L2L7':F(-24500,3),
   'L5L5':F(2450),'L5L7':F(4900),'L7L7':F(-2450,3),'Li2(-4)':F(-9800),'Li2(-5/2)':F(19600,3)}}
PI2={'1/64':F(-1,24),'-1/128':F(-1,12),'-1/768':F(13,6),'1/1600':F(25,8),'-1/156800':F(-8575,12)}
def image(name,p):
    tot=0
    for k,c in ARCH[name].items():
        if k.startswith('Li2'): v=Lam(Fr(k[4:-1]),p)
        else:
            ls=[int(x) for x in k.split('L')[1:]]
            v=1
            for l in ls: v=v*q(l,p)%p
        tot+=md(c,p)*v
    return tot%p
def rdual(p,name):
    A,B,z=SERIES[name]; zz=md(z,p)
    def dmul(x,y): return ((x[0]*y[0])%p,(x[0]*y[1]+x[1]*y[0])%p)
    def dinv(x): i=pow(x[0],-1,p); return (i,(-x[1]*i*i)%p)
    r=[(1,0)]; rm=(0,0)
    prev2=(0,0)
    for k in range(1,p):
        n=(k,1); n3=dmul(dmul(n,n),n)
        Pv=(2*(2*k-1)*(12*k*k-12*k+4)%p,(4*(12*k*k-12*k+4)+2*(2*k-1)*(24*k-12))%p)
        Qv=(128*(k-1)*(2*k-3)*(2*k-1)%p,128*((2*k-3)*(2*k-1)+2*(k-1)*(2*k-1)+2*(k-1)*(2*k-3))%p)
        a=dmul(Pv,r[-1]); b=dmul(Qv,r[-2] if k>=2 else (0,0))
        r.append(dmul(dinv(n3),((a[0]-b[0])%p,(a[1]-b[1])%p)))
    R0=sum((A+B*k)*r[k][0]*pow(zz,k,p) for k in range(p))%p
    R1=sum((B*r[k][0]+(A+B*k)*r[k][1])*pow(zz,k,p) for k in range(p))%p
    return R0,R1
if __name__=='__main__':
    for name in ARCH:
        A,B,z=SERIES[name]
        res=[]
        for p in primerange(29,400):
            if any(Fr(x).numerator%p==0 or Fr(x).denominator%p==0 for x in [A,B,z,7,5,3]): continue
            sg=sigma_dual(p); chi=1 if p%4==1 else -1
            E=chi*pow(4,-1,p)*euler_mod(p)%p
            T1,Y=YT(p,name,sg)
            diff=(Y-image(name,p))%p
            R0,R1=rdual(p,name)
            # find rational c with diff == c*chi*E, and compare R1 with chi*?
            c=diff*pow(chi*E%p,-1,p)%p
            res.append((p,c,R1*pow(chi,-1,p)%p,R0))
        # reconstruct c as small rational
        from sympy import Rational
        def ratrec(a,p):
            for d in range(1,500):
                n=a*d%p
                if n<p//2 and n<5*10**5: return Fr(n,d)
                if p-n<5*10**5: return Fr(n-p,d)
        print(name,[ (p,ratrec(c,p),ratrec(r1,p)) for p,c,r1,r0 in res[:6]])
