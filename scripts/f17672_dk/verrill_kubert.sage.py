# Verrill's pencil (Doran-Kerr row 4-1, level Gamma_0(6)^{+3}) versus Kubert's X_1(6) family (2026-12-29).
# Checks: (1) W3 on Kubert's parameter c is c -> 1/(9c): j(E_c/<2P>) = j(E_{1/(9c)}), with quadratic twist -27c^2 (~ -3).
#         (2) with x(c) = c/((9c+1)(c+1)) (invariant under c -> 1/(9c), x(+-1/3) = 1/16, 1/4),
#             x F(x) = omega(c) omega(1/(9c)) / (3 sqrt 3)  to O(c^N),
#             F(x) = sum Domb_n x^n, omega(c) = c4(E_c)^{-1/4} 2F1(1/12,5/12;1;1728/j(E_c)).
from sage.all import *
from math import comb
N=80
Rc=PolynomialRing(QQ,'c'); c=Rc.gen(); Kf=Rc.fraction_field()
E=EllipticCurve(Kf,[1-c,-(c+c**2),-(c+c**2),0,0])
P=E(0,0); Q=2*P; x2=Q[0]/Q[2]
X=PolynomialRing(Kf,'X').gen()
E3=E.isogeny(X-x2).codomain()
Ew=EllipticCurve(Kf,[1-1/(9*c),-(1/(9*c)+1/(81*c**2)),-(1/(9*c)+1/(81*c**2)),0,0])
print('(1) j(E_c/<2P>) == j(E_{1/9c}):', E3.j_invariant()==Ew.j_invariant())
print('    twist parameter:', Kf(E3.c6()*Ew.c4()/(E3.c4()*Ew.c6())).factor())
Ps=PowerSeriesRing(QQ,'s',default_prec=N); s=Ps.gen()
def ser(f): f=Kf(f); return Ps(f.numerator()(s))/Ps(f.denominator()(s))
def hyp(z):
    out=Ps(0); t=Ps(1); a=QQ(1)/12; b=QQ(5)/12
    for n in range(N): out+=t; t=t*(a+n)*(b+n)/(1+n)**2*z
    return out
j=E.j_invariant(); c4=E.c4()
h1=hyp(ser(1728/j)); h2=hyp(ser((1728/j)(1/(9*c))))
A=ser(c4); B=ser(c**4*c4(1/(9*c)))
D=[sum(comb(n,k)**2*comb(2*k,k)*comb(2*n-2*k,n-k) for k in range(n+1)) for n in range(N)]
xs=ser(c/((9*c+1)*(c+1)))
F=sum(Ps(d)*xs**n for n,d in enumerate(D))
# x F = omega(c) omega(1/9c)/(3 sqrt3)  <=>  (F/(h1 h2))^4 * A * B == ((9c+1)(c+1))^4/729
G=(F/(h1*h2))**4*A*B - ser(((9*c+1)*(c+1))**4/729)
nz=[i for i in range(G.prec()-1) if G[i]!=0]
print('(2) identity holds through order', G.prec()-2, ':', nz==[])
