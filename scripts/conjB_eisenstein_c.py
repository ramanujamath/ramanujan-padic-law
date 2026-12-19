"""Conjecture B, the L-value coefficient as a CM value of an Eisenstein function (2026-12-19).

For a C-family (a,b,c) with period F(x)=sum binom(2n,n)u_n x^n, P(x)=1-4ax+16cx^2 and nome q (t = q+..., x = x(t)),
the weight-4 form h = F^2 sqrt(P) is identified as a combination of E4(d tau + j/m) (exact, to q^59).
With G(tau) = Im(tau)^2/(4 pi^2) sum' |m+n tau|^-4 and the dictionary  d^2 E4(d tau + j/m) <-> 240 G(d tau + j/m)
(the one of Theorem c of the main paper, where h = M^(l) = (l^2 E4(q^l)-E4(q))/(l^2-1)),
put D_h = 240 sum b_{d,j,m} G(d tau + j/m)/d^2 and predict the coefficient c of L(3-p,chi_D) in the p^3 term of S_p by
      c L(2,chi_D) = -gamma z B D_h(tau_z)/sqrt(P(z)),   gamma = 2b  (constant term of the x-part of L_3),
B the coefficient of n in A+Bn, tau_z the CM point (x(t0)=z, t0 the root nearest 0, q0 = t0 exp(g/f)).
Compared with the fitted coefficients of Conjecture B (data/anomalous/p3_status.json and the fit files it names).
Usage: python3 scripts/conjB_eisenstein_c.py  > data/anomalous/conjB_eisenstein_c.txt
"""
import json, sys, sympy
from fractions import Fraction as Fr
from mpmath import mp, mpf, sqrt, pi, zeta, gamma, besselk, log, exp, re, im, findroot, polyroots, mpc
mp.dps=40
NQ=60
def ser_ops(N):
    def mul(a,b):
        c=[0]*N
        for i,x in enumerate(a):
            if x==0: continue
            for j in range(N-i): c[i+j]+=x*b[j]
        return c
    def inv(a):
        b=[0]*N; b[0]=1/a[0] if not isinstance(a[0],Fr) else Fr(1)/a[0]
        for n in range(1,N): b[n]=-sum(a[k]*b[n-k] for k in range(1,n+1))*b[0]
        return b
    def sqrt1(a):
        b=[0]*N; b[0]=Fr(1)
        for n in range(1,N): b[n]=(a[n]-sum(b[k]*b[n-k] for k in range(1,n)))/2
        return b
    def expo(a): # a[0]=0
        b=[0]*N; b[0]=Fr(1)
        for n in range(1,N): b[n]=sum(k*a[k]*b[n-k] for k in range(1,n+1))/n
        return b
    def comp(a,s): # a(s(q)), s[0]=0
        r=[Fr(0)]*N; p=[Fr(1)]+[Fr(0)]*(N-1)
        for k in range(N):
            if k>0: p=mul(p,s)
            if a[k]!=0: r=[r[i]+a[k]*p[i] for i in range(N)]
        return r
    def revert(s): # s=q+..., find t(q) with s(t(q))=q
        t=[Fr(0),Fr(1)]+[Fr(0)]*(N-2)
        for it in range(N):
            e=comp(s,t); d=[e[i]-(1 if i==1 else 0) for i in range(N)]
            if all(x==0 for x in d): break
            # Newton: t -= d / s'(t)
            ds=[ (k+1)*s[k+1] for k in range(N-1)]+[Fr(0)]
            t=[t[i]-x for i,x in enumerate(mul(d,inv(comp(ds,t))))]
        return t
    return mul,inv,sqrt1,expo,comp,revert
def coeffs(a,b,c,N,exact=True):
    one=Fr(1) if exact else mpf(1)
    u=[one*1, one*b]; w=[0*one, None]
    for n in range(1,N-1):
        u.append(((a*n*n+a*n+b)*u[n]-c*n*n*u[n-1])/((n+1)**2))
    w=[0*one]*N
    for n in range(1,N):
        m=n-1; val=-2*n*u[n] + (a*m*m+a*m+b)*w[m] + (2*a*m+a)*u[m]
        if n>=2: m2=n-2; val-= c*((m2+1)**2*w[m2]+2*(m2+1)*u[m2])
        w[n]=val/(n*n)
    return u,w
def E4(d,N):
    e=[Fr(0)]*N; e[0]=Fr(1)
    for n in range(1,N):
        if n%d==0:
            m=n//d; e[n]=240*sum(Fr(k)**3 for k in range(1,m+1) if m%k==0)
    return e
def h_eis(a,b,c):
    N=NQ; mul,inv,sqrt1,expo,comp,revert=ser_ops(N)
    u,w=coeffs(a,b,c,N)
    f=u[:N]; gf=mul(w[:N],inv(f))
    qt=[Fr(0)]+expo(gf)[:N-1]   # q = t exp(g/f)
    t=revert(qt)
    one=[Fr(1)]+[Fr(0)]*(N-1)
    t2=mul(t,t); t3=mul(t2,t)
    num=[t[i]-a*t2[i]+c*t3[i] for i in range(N)]; den=[one[i]-c*t2[i] for i in range(N)]
    x=mul(num,inv(mul(den,den)))
    fq=comp(f,t); F=mul(den,mul(fq,fq))
    x2=mul(x,x); P=[one[i]-4*a*x[i]+16*c*x2[i] for i in range(N)]
    h=mul(mul(F,F),sqrt1(P))
    import math
    ds=[(d,0,1) for d in sorted(set(d for d in range(1,33) if (72%d==0) or d in (8,16,32)))]
    ds+=[(d,j,m) for m in (2,3,4) for j in range(1,m//2+1) for d in (1,2,3,4,6,8,9,12) ]
    def col(d,j,m):
        e=E4(d,N); out=[e[0]]
        for n in range(1,N):
            if n%d==0:
                k=n//d; fac=2*math.cos(2*math.pi*k*j/m) if 2*j!=m else (-1)**k
                fac=round(fac) 
                out.append(e[n]*fac if j>0 else e[n])
            else: out.append(0)
        if j>0: out[0]=2 if 2*j!=m else 1
        return out
    M=sympy.Matrix([[col(*dd)[n] for dd in ds] for n in range(N)]); v=sympy.Matrix(h)
    sol,params=M.gauss_jordan_solve(v)
    sol=sol.subs({p:0 for p in params})
    res=M*sol-v
    return {d:sympy.Rational(sol[i]) for i,d in enumerate(ds) if sol[i]!=0}, all(r==0 for r in res)
def Eser(tau):
    x,y=re(tau),im(tau); s=2
    t=2*zeta(4)*y**2+2*sqrt(pi)*gamma(s-mpf(1)/2)*zeta(3)/gamma(s)/y
    S=0
    for n in range(1,int(12/(y))+40):
        sig=sum(mpf(dd)**(-3) for dd in range(1,n+1) if n%dd==0)
        S+=2*n**(mpf(3)/2)*sig*besselk(mpf(3)/2,2*pi*n*y)*mp.cos(2*pi*n*x)
    return (t+4*pi**2*sqrt(y)*S)/(4*pi**2)
def L2(D):
    from sympy import kronecker_symbol
    Nn=abs(D); return sum(int(kronecker_symbol(D,k))*zeta(2,mpf(k)/Nn) for k in range(1,Nn))/Nn**2
def tau_z(a,b,c,z,NT=1500):
    u,w=coeffs(a,b,c,NT,exact=False)
    roots=polyroots([c*z, -2*c*0-0, 0,0,0][:1]+[0],maxsteps=10) if False else None
    # solve t(1-at+ct^2)=z(1-ct^2)^2 : c^2 z t^4 + c t^3 -(a+2cz) t^2 ... expand
    coeff=[-c*c*z, c, -(a)+2*c*z, 1, -z]  # from t - a t^2 + c t^3 - z(1-2ct^2+c^2t^4)=0 -> -c^2 z t^4 + c t^3 + (-a+2cz) t^2 + t - z
    rts=polyroots(coeff,maxsteps=200,extraprec=80)
    t0=min(rts,key=lambda r: abs(r)); 
    f=sum(u[n]*t0**n for n in range(NT)); g=sum(w[n]*t0**n for n in range(NT))
    q0=t0*exp(g/f)
    tau=log(q0)/(2j*pi)
    if im(tau)<0: tau=-tau
    return t0,q0,tau
import os
ROOT=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data','anomalous')
st=json.load(open(os.path.join(ROOT,'p3_status.json'))); d=[]
for e0 in st:
    r=[r for r in (lambda x: x if isinstance(x,list) else list(x.values()))(json.load(open(os.path.join(ROOT,e0['src'])))) if r.get('i')==e0['i']][0]
    fam=r['fam']
    if not any(fam.startswith(x) for x in ('(10','L8','(17','Leg','L9')): continue   # C-families with E4-type h; 6A/L5 have imaginary k
    Lk=[v for k,v in r['fit'].items() if k=='L' or k.startswith('L-')]
    d.append(dict(i=e0['i'],fam=fam,z=r['z'],A=r['A'],B=r['B'],D=r['D'],kind=e0['kind'],fit={'L':Lk[0] if len(Lk)==1 else None}))
fams={}
for e in d:
    fam=e['fam']
    if fam.startswith('AZ'): continue
    import re as _re
    nums=list(map(int,_re.findall(r'-?\d+',fam[fam.index('('):].split(')')[0])))
    a,b,c=nums[:3]
    if (a,b,c) not in fams: fams[(a,b,c)]=h_eis(a,b,c); print(fam,(a,b,c),fams[(a,b,c)],flush=True)
    bd,ok=fams[(a,b,c)]
    if not ok: print('  h not Eisenstein E4-combination'); continue
    z=Fr(e['z']); zz=mpf(z.numerator)/z.denominator
    t0,q0,tau=tau_z(a,b,c,zz)
    def Gt(dd):
        d_,j,m=dd
        if j==0: return Eser(d_*tau)
        if 2*j==m: return Eser(d_*tau+mpf(j)/m)
        return Eser(d_*tau+mpf(j)/m)+Eser(d_*tau-mpf(j)/m)
    Dh=240*sum(mpf(bv.p)/bv.q/dd[0]**2*Gt(dd) for dd,bv in bd.items())
    Pz=1-4*a*zz+16*c*zz*zz
    cpred=-2*b*zz*e['B']*Dh/(sqrt(Pz)*L2(e['D']))
    fitc=Fr(e['fit']['L']) if e['fit']['L'] else None
    ok = fitc is not None and abs(cpred-mpf(fitc.numerator)/fitc.denominator)<mpf(10)**-20
    print(e['i'],fam,e['z'],e['kind'],'D=%d'%e['D'],'tau',mp.nstr(tau,10),'c_pred',mp.nstr(cpred,25),'fit',e['fit']['L'],'MATCH' if ok else 'DIFF',flush=True)
