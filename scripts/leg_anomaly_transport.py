"""Round 21 (agent-M): the p^2 anomaly of the twelve Leg32/Leg54 series, transported to the good side.
(a) Operator identity (sympy): D_C[(1-lam x)^{-1/2} Y(w)] = (1-lam x)^{-1/2} (D_g Y)(w), w = -x/(1-lam x),
    for Leg54 (lam=108, D_g = th^3 - 6w(2th+1)(3th+1)(3th+2)) and Leg32 (lam=64, D_g = th^3 - 8w(2th+1)^3),
    with D_C = th^3 - 2x(2th+1)(a th^2+a th+b) + 4c x^2(th+1)(2th+1)(2th+3).
(b) Hence s (D_C s = x, s_0=0, s_1=1) is s = (1-lam x)^{-1/2} Y(w), D_g Y = -w(1-lam w)^{-3/2}, Y_k = g_k sum_{j<=k} c_j,
    c_j = -27^j j!^3/(54 j^2 (3j)!) (Leg54), c_j = -16^j/(32 j^2 C(2j,j)^2) (Leg32).
(c) Mod p: sum_{n<p}(A+Bn) s_n z^n == ((1-lam z)/p) sum_{k<=(p-1)/2} (alpha+beta k) Y_k w0^k, so
    S_p == A chi p + p^2 4c eps_p z ((1-lam z)/p) sum_{k<=(p-1)/2}(alpha+beta k) Y_k w0^k  (mod p^3),
    checked against the data for all twelve series, 23 <= p < 400.
Usage: python3 scripts/leg_anomaly_transport.py [--sympy]"""
import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import SERIES, load
from fractions import Fraction as Fr
from sympy import jacobi_symbol
def md(x,p): x=Fr(x); return x.numerator*pow(x.denominator,-1,p)%p
FAM={'Leg (54,21,729)':(54,21,729,108,lambda k:Fr(6*(2*k-1)*(3*k-1)*(3*k-2),k**3)),
     'Leg (32,12,256)':(32,12,256,64,lambda k:Fr(8*(2*k-1)**3,k**3))}
def transported(i,p):
    fam,z,A,B,D=SERIES[i]; a,b,c,lam,rat=FAM[fam]
    u0,u1=1,b
    for n in range(2,p):
        u0,u1=u1,((a*n*n-a*n+b)*u1-c*(n-1)**2*u0)*pow(n*n,-1,p)%p
    eps=u1%p
    w0=-z/(1-lam*z); al=A-Fr(lam,2)*B*w0; be=B*(1-lam*w0)
    h=(p-1)//2
    f=[0]*(h+1); Cj=1
    for j in range(1,h+1):
        f[j]=(-pow(lam,j-1,p)*Cj)%p; Cj=Cj*md(Fr(2*j+1,2*j),p)%p
    tot=0; W=md(w0,p)
    for k in range(1,h+1):
        Yk=0; r=1
        for j in range(k,0,-1):
            Yk=(Yk+f[j]*r*md(Fr(1,j**3),p))%p; r=r*md(rat(j),p)%p
        tot=(tot+md(al+be*k,p)*Yk*pow(W,k,p))%p
    leg=jacobi_symbol(md(1-lam*z,p),p)
    return leg*4*c*eps*md(z,p)*tot%p
for i in range(53,65):
    fam,z,A,B,D=SERIES[i]
    ok=n=0
    for p,ch,S,L in load(i):
        if p<23 or p>400: continue
        if any(t%p==0 for t in (z.numerator,z.denominator,(1-FAM[fam][3]*z).numerator,A)): continue
        e=(S-A*ch*p)%p**3
        if e%(p*p): continue
        n+=1; ok+=(e//(p*p))%p==transported(i,p)
    print(i,fam,z,ok,'/',n,flush=True)
if '--sympy' in sys.argv:
    import sympy as sp
    x, u, t = sp.symbols('x u t'); Yf = sp.Function('Y')
    for name, (a, b, c, lam, gpoly, k0) in {'Leg54': (54, 21, 729, 108, (2*t+1)*(3*t+1)*(3*t+2), 6), 'Leg32': (32, 12, 256, 64, (2*t+1)**3, 8)}.items():
        W = -x/(1-lam*x); y = (1-lam*x)**sp.Rational(-1, 2)*Yf(W)
        ts = [y]
        for _ in range(3): ts.append(sp.simplify(x*sp.diff(ts[-1], x)))
        ap = lambda P: sum(cf*ts[i] for i, cf in enumerate(sp.Poly(P, t).all_coeffs()[::-1]))
        DC = ap(t**3) - 2*x*ap((2*t+1)*(a*t**2+a*t+b)) + 4*c*x**2*ap((t+1)*(2*t+1)*(2*t+3))
        us = [Yf(u)]
        for _ in range(3): us.append(u*sp.diff(us[-1], u))
        Dg = us[3] - k0*u*sum(cf*us[i] for i, cf in enumerate(sp.Poly(gpoly, t).all_coeffs()[::-1]))
        print(name, 'D_C(gauge Y)/(D_g Y) =', sp.factor(sp.simplify(DC/Dg.subs(u, W).doit())))
