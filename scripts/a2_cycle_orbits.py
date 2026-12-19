"""The CM cycle of (tau_z, u_+) for the five quadratic series of (10,3,9) (prop:cyclesplit).
For each z: factor F_z(t) (roots = t-coordinates of Z_z = x^{-1}(z)) over E = Q(sqrt D_z, sqrt -3)
and print s = sqrt(P(x)) at the roots of each factor. s is a rational function of t with s o W_Q = eps_Q s,
so G^eps(., u_+) has the sign of s on each Gal(Qbar/E)-orbit.
Result (2026-12-19): z=-1/45: four orbits of size 1 (G^eps constant on the cycle);
the other four: orbits {tau, W tau} of size 2 with opposite s, so the cycle sum of G^eps is 0."""
from sympy import *
t=symbols('t')
s=(9*t**2-18*t+1)*(9*t**2-2*t+1)/((3*t-1)**2*(3*t+1)**2)
for z,D in [(Rational(-1,45),-15),(Rational(1,900),-168),(Rational(1,10404),-312),(Rational(-1,396),-132),(Rational(-1,1123596),-708)]:
    Fz=expand(z.q*t*(1-t)*(1-9*t)-z.p*(1-9*t**2)**2)
    facs=factor_list(Fz,extension=[sqrt(D),sqrt(-3)])[1]
    out=[]
    for f,e in facs:
        rts=Poly(f,t).nroots(n=40)
        out.append([N(s.subs(t,r),12) for r in rts])
    print(z, 'orbits over E with s-values:', out, ' sqrt P(z)=',N(sqrt(1-40*z+144*z**2),12))
