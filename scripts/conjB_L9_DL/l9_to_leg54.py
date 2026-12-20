"""L9 scalar congruences (W),(C1)-(C3) of prop:DLL9red in terms of Leg54's (M1)-(M5) (thm:DLleg54red) and (Y1)-(Y3).
(a) symbolic: the weights of the full sums S_* (r from 1 to p-1) behind (W),(C1)-(C3) are combinations of the weights of
    (M1)-(M5) plus, for (C2),(C3), the weight of Z = sum G_r/r^2 (Q - H_{3r} + H_r + 2/(3r)), Z = Q*Y1 - Y2 + (2/3) Y3.
(b) exact: sum_r t(n,r)/r^2 = -2H_n^2, sum_r t(n,r)/r^3 = -(4/3)H_n^3 - (2/3)H^(3)_n for n<=14.
(c) numeric: (Y1) Y1==-9/2 Q^2, (Y2) Y2==8/3 B, (Y3) Y3==9/2 Q^3+8/3 B mod p, and (W),(C1)-(C3) via full sums, 13<=p<200."""
import sympy as sp
from fractions import Fraction as Fr
from math import factorial, comb
from sympy import bernoulli, primerange
x,h,h2,e,u,Q=sp.symbols('x h h2 e u Q')   # x=D_r=3H_{3r}-4H_r, h=H_{r-1}, h2=H^(2)_{r-1}, e=E_r, u=1/r; Q=q_p(3), Leg54's Q=q_p(27)==3Q mod p
H3m1=x/3+sp.Rational(4,3)*h+u; Hr=h+u
H23m1=sp.Rational(4,9)*(h2+u**2)-sp.Rational(2,9)*e-u**2/9; H2r=h2+u**2
S={'S0':1,'S1':H3m1,'S2':Hr,'S11':H3m1**2,'S12':H3m1*Hr,'S22':Hr**2,'S3':H23m1,'S4':H2r}
L=[1,h,x+h,h*(x-3*Q+h)-h2,e+x**2/2+h*x/2]   # weights of (M1)..(M5) (M4 mod p)
c=sp.symbols('c0:5')
Zw=u**2/3+u*(Q-h/3-x/3)
def red(w):
    w=sp.expand(w); w0=w.subs(u,0)
    sol=sp.solve(sp.Poly(sp.expand(w0-sum(ci*li for ci,li in zip(c,L))),x,h,h2,e).coeffs(),c,dict=True)[0]
    rest=sp.expand(w-sum(sol.get(ci,0)*li for ci,li in zip(c,L)))
    return [sp.factor(sol.get(ci,0)) for ci in c], sp.simplify(rest/Zw) if rest!=0 else 0
conds={'W':2*Q*S['S0']-2*S['S1']+2*S['S2'],'C1':S['S0']*Q**2-S['S11']+2*S['S12']-S['S22']+S['S3']-S['S4']/3,
 'C2 (without -w1/2)':S['S1']*Q-S['S11']/2+S['S22']/2+S['S3']/2+S['S4']/6,'C3':S['S2']*Q-S['S12']+S['S22']+S['S4']/3}
for k,w in conds.items(): print('(a)',k,'= sum over (M1..M5) with coefficients',*red(w),'* Z')
def t(n,r): return (-1)**r*comb(n,r)*comb(n+r,r)
H=lambda n,k=1: sum((Fr(1,i**k) for i in range(1,n+1)),Fr(0))
print('(b)',all(sum(Fr(t(n,r),r**2) for r in range(1,n+1))==-2*H(n)**2 and
   sum(Fr(t(n,r),r**3) for r in range(1,n+1))==-Fr(4,3)*H(n)**3-Fr(2,3)*H(n,3) for n in range(15)))
def vp(z,p):
    if z==0: return 99
    v=0;a,b=z.numerator,z.denominator
    while a%p==0: a//=p; v+=1
    while b%p==0: b//=p; v-=1
    return v
bad=[]
for p in primerange(13,200):
    G=lambda r: Fr(factorial(3*r),factorial(r)**3*27**r)
    H1=[Fr(0)]
    for i in range(1,3*p): H1.append(H1[-1]+Fr(1,i))
    q=Fr(3**(p-1)-1,p); B=Fr(str(bernoulli(p-3)))
    Y1=sum(G(r)/r**2 for r in range(1,p)); Y2=sum(G(r)*(H1[3*r]-H1[r])/r**2 for r in range(1,p)); Y3=sum(G(r)/r**3 for r in range(1,p))
    ok=(vp(Y1+Fr(9,2)*q*q,p)>=1,vp(Y2-Fr(8,3)*B,p)>=1,vp(Y3-Fr(9,2)*q**3-Fr(8,3)*B,p)>=1)
    if not all(ok): bad.append((p,ok))
print('(c) (Y1),(Y2),(Y3) at 13<=p<200; failures:',bad)
