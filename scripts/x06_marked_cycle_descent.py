# Companion to scripts/x06_marked_cycle.py (Lemmas lem:markedQ, lem:markedind in the draft).
# (1) The marked cycle in the Q(v)-rational Velu model E'_V of E_v/C_3:
#     W = {x' = lambda x + x_R}, f = Y'_V - c Y, with only c = sqrt(-3)(v+3)^3/9 irrational.
# (2) Exact orders of P1 (on the twist E^{d1}) and P1' (on E'^{d2}) modulo several good primes.
#     Different orders at two good odd primes => infinite order.
from sympy import symbols, rem, expand, factor
from fractions import Fraction as Fr
v,x,X,r=symbols('v x X r')                     # r = sqrt(-3), reduce modulo r^2+3
a1,a3=v,v+2
A4,A6=-5*a1*a3,-a1**3*a3-7*a3**2              # Velu quotient by <(0,0)>, same a1,a3
xR=-a1**2/3
FV=lambda t: t**3+A4*t+A6+(a1*t+a3)**2/4
F=lambda t: t**3+(a1*t+a3)**2/4
a1p=r*a1; a3p=-r*(a1**3-27*a3)/9
red=lambda e: rem(expand(e),r**2+3,r)
assert red(FV(X+xR)-(X**3+(a1p*X+a3p)**2/4))==0   # normal form of prop:markedcycle(b) = Velu model shifted by x_R, same Y'
lam=-(v+3)**2/3; c=r*(v+3)**3/9
print("W: x' =",factor(lam*x+xR),"   x'(T') =",factor(-lam+xR))
print("F_V(lam x + x_R) - c^2 F(x) =",factor(red(FV(lam*x+xR)-c**2*F(x))))
print("c^2 =",factor(red(c**2)))

def models(v):
    v=Fr(v); a1,a3=v,v+2; A4,A6=-5*a1*a3,-a1**3*a3-7*a3**2
    d1=-(3*v*v+4*v+12); d2=3*(3*v*v+4*v+12)
    lam=-(v+3)**2/3; xR=-v*v/3
    x1=-(v*v+4*v+12)/v**2; eta1=4*(v+3)/v**3          # P1  = (x1, eta1 * sqrt(d1))
    xp=lam*x1+xR; eta2=4*(v+3)**4/(9*v**3)            # P1' = (xp, eta2 * sqrt(d2))
    def cub(c2,c1,c0,d,x,eta):                        # d*eta^2 = x^3+c2x^2+c1x+c0  ->  Y^2 = X^3+...
        assert d*eta*eta==x**3+c2*x*x+c1*x+c0
        return (d*c2,d*d*c1,d**3*c0),(d*x,d*d*eta)
    return (cub(a1*a1/4,a1*a3/2,a3*a3/4,d1,x1,eta1),
            cub(a1*a1/4,A4+a1*a3/2,A6+a3*a3/4,d2,xp,eta2))
def red_q(q,p): return q.numerator*pow(q.denominator,-1,p)%p
def order_mod(E,p):
    (a2,a4,a6),(x0,y0)=E
    if any(t.denominator%p==0 for t in (a2,a4,a6,x0,y0)): return None
    A2,B4,B6,X0,Y0=[red_q(t,p) for t in (a2,a4,a6,x0,y0)]
    if (-4*A2**3*B6+A2**2*B4**2+18*A2*B4*B6-4*B4**3-27*B6**2)%p==0: return None
    def add(P,Q):
        if P is None: return Q
        (x1,y1),(x2,y2)=P,Q
        if x1==x2:
            if (y1+y2)%p==0: return None
            l=(3*x1*x1+2*A2*x1+B4)*pow(2*y1,-1,p)%p
        else: l=(y2-y1)*pow(x2-x1,-1,p)%p
        x3=(l*l-A2-x1-x2)%p; return (x3,(-y1-l*(x3-x1))%p)
    R=(X0,Y0); k=1
    while R is not None: R=add(R,(X0,Y0)); k+=1
    return k
for vv in (1,2):
    E1,E2=models(vv)
    print('v =',vv)
    print("  order of P1  mod p:",[(p,order_mod(E1,p)) for p in (7,11,13,17) if order_mod(E1,p)])
    print("  order of P1' mod p:",[(p,order_mod(E2,p)) for p in (7,11,13,17) if order_mod(E2,p)])
