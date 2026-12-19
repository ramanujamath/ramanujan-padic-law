"""The constant r_1 of Theorem thm:Afromcomp (Proposition prop:r1).
(1) Leading coefficient of the quadratic differential g (dq/q)^2 = 2 dx^2/(x sqrt(P(x))) at the poles u_+-, in a local
    coordinate w on X_0(6): +-2/3 (dw/w)^2.  Symbolic in the Hauptmodul t (x = t(1-10t+9t^2)/(1-9t^2)^2, u_+- at t = +-1/3),
    and numerically from eta quotients: (2 pi i)^2 (tau-u)^2 g(tau) -> +-2/3 as tau -> u.
(2) Coleman's dictionary constant r_0 in Katz's frame: the omega*eta component of the Sym^2-valued primitive is -2 theta F.
(3) r_1 = 2 r_0/(3a) up to sign with a = +-2/9, i.e. |r_1| = 6, and the resulting q_z for the thirteen series.
Run: python3 a2_r1_constant.py   (needs sympy, mpmath)"""
import sympy as sp
from fractions import Fraction as Fr
from math import isqrt
import mpmath as mpm
t,w=sp.symbols('t w')
x=t*(1-10*t+9*t**2)/(1-9*t**2)**2
P=1-40*x+144*x**2
for t0,name in ((sp.Rational(1,3),'u_+'),(sp.Rational(-1,3),'u_-')):
    xs=sp.simplify(x.subs(t,t0+w))
    dx=sp.diff(xs,w)
    Ps=sp.factor(sp.simplify(P.subs(t,t0+w)))
    # (dx)^2/(x sqrt P) * w^2  ->  leading coefficient; sqrt P = 12 x (1 + O(1/x)) up to the branch sign
    expr=sp.simplify(2*dx**2*w**2/(xs*12*xs*sp.sqrt(sp.simplify(Ps/(144*xs**2)))))
    lead=sp.limit(expr,w,0)
    print(name,': g (dq/q)^2 = 2dx^2/(x sqrt P) ~ (',lead,') (dw/w)^2  [sign = branch of sqrt P]')
mpm.mp.dps=30
def eta(tau,N=300):
    q=mpm.exp(2j*mpm.pi*tau); p=mpm.mpc(1); qn=mpm.mpc(1)
    for n in range(1,N): qn*=q; p*=(1-qn)
    return mpm.exp(2j*mpm.pi*tau/24)*p
def tf(tau): return eta(tau)**4*eta(6*tau)**8/(eta(2*tau)**8*eta(3*tau)**4)
def xf(tau):
    T=tf(tau); return T*(1-10*T+9*T**2)/(1-9*T**2)**2
for name,u in (('u_+',mpm.mpc(mpm.mpf(1)/4,mpm.sqrt(3)/12)),('u_-',mpm.mpc(mpm.mpf(1)/2,mpm.sqrt(3)/6))):
    tau=u+mpm.mpf('1e-6')*mpm.mpc(1,1)
    X=xf(tau); thx=mpm.diff(xf,tau)/(2j*mpm.pi)
    g=2*thx**2/(X*mpm.sqrt(1-40*X+144*X**2))      # s = 2(theta x)^2/(x g) = sqrt(P(x)) (Lemma lem:ALfrob)
    print(name,': (2 pi i)^2 (tau-u)^2 g(tau) at |tau-u| = 1.4e-6:',mpm.nstr((2j*mpm.pi)**2*(tau-u)**2*g,10))
# (2) Katz frame: nabla omega = eta (x) dq/q, nabla eta = 0; solve nabla(F0 w^2 + F1 w e + F2 e^2) = G w^2 (x) dq/q
G,F=sp.symbols('G F')   # theta^3 F = G
F0,F1,F2=sp.symbols('F0 F1 F2')
# theta F0 = G, 2F0 + theta F1 = 0, F1 + theta F2 = 0  =>  F2 = 2F, F1 = -2 theta F, F0 = theta^2 F
print('(2) Coleman/Katz: F# = theta^2F omega^2 - 2 theta F omega eta + 2F eta^2, so r_0 = -2')
# (3)
a=Fr(2,9); r0=-2; r1=abs(Fr(2*r0)/(3*a)); print('(3) a = 2/9 (up to sign), r_1 = 2 r_0/(3a) up to sign:',r1)
Dz={Fr(1,54):-3,Fr(1,100):-8,Fr(-1,12):-4,Fr(1,324):-120,Fr(-1,108):-84,Fr(-1,2700):-228,Fr(-1,24300):-372,Fr(1,39204):-408,
    Fr(-1,45):-15,Fr(1,900):-168,Fr(1,10404):-312,Fr(-1,396):-132,Fr(-1,1123596):-708}
Bz={Fr(1,54):5,Fr(1,100):16,Fr(-1,12):8,Fr(1,324):80,Fr(-1,108):56,Fr(-1,2700):1976,Fr(-1,24300):22568,Fr(1,39204):9520,
    Fr(-1,45):7,Fr(1,900):7,Fr(1,10404):65,Fr(-1,396):40,Fr(-1,1123596):36040}
mz={Fr(-1,45):5,Fr(1,900):6,Fr(1,10404):2,Fr(-1,396):33,Fr(-1,1123596):177}
for z in Dz:
    Pz=1-40*z+144*z*z; v=Fr(-3)*Pz/Dz[z]/mz.get(z,1)
    rt=Fr(isqrt(v.numerator),isqrt(v.denominator)); assert rt*rt==v
    q=r1*rt/(2*9*Bz[z]*z)
    print('   z =',str(z).rjust(12),'  |q_z| =',abs(q))
