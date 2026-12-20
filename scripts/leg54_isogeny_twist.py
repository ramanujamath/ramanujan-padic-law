# Leg54: the 3-isogeny E_t -> E_t/C_3 (kernel xi=0, i.e. x=0 below) versus E_{1-t}.
# Velu quotient of y^2=x^3-27x^2+216(1-t)x-432(1-t)^2 by <(0,y0)>; prints c4, c6 of both curves,
# the ratio u^2=(c6q*c4p)/(c6p*c4q) (a constant, -3: isomorphic over Q(sqrt-3)(t)) and j-difference 0.
from sympy import *
t=symbols('t')
def c46(a2,a4,a6):
    b2=4*a2; b4=2*a4; b6=4*a6
    b8=b2*a6-a4**2  # a1=a3=0: b8 = a1^2a6+4a2a6-a1a3a4+a2a3^2-a4^2 = 4a2a6 - a4^2
    b8=4*a2*a6-a4**2
    c4=b2**2-24*b4; c6=-b2**3+36*b2*b4-216*b6
    return expand(c4),expand(c6)
s=1-t
# E_t
E=( -27, 216*s, -432*s**2)
# Velu quotient by <(0,y0)>
a2,a4,a6=E
x0=0; y0sq=a6
gx=3*x0**2+2*a2*x0+a4; v=2*gx; u=4*y0sq; w=u+x0*v
Q=(a2, a4-5*v, a6-4*a2*v-7*w)
Ep=(-27,216*t,-432*t**2)
c4q,c6q=c46(*Q); c4p,c6p=c46(*Ep)
print(factor(c4q),'|',factor(c4p))
print(factor(c6q),'|',factor(c6p))
r=factor(c6q*c4p/(c6p*c4q))
print('u^2 =',r)
j1=factor(c4q**3/(c4q**3-c6q**2)); j2=factor(c4p**3/(c4p**3-c6p**2)); print(simplify(j1-j2))
