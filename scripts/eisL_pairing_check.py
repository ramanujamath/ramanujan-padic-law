# Used in the proof of thm:eisL (sec/digits.tex). Run: python3 scripts/eisL_pairing_check.py
# Check that the C-family operator L_3 = P th^3 + ... admits the symmetric-square pairing J with
# J_{20}=J_{02}=P, J_{11}=-P, J_{10}=J_{01}=(th P)/2, upper-right zero, and theta J + M^T J + J M = 0.
import sympy as sp
x,a,b,c=sp.symbols('x a b c')
th=lambda f: sp.expand(x*sp.diff(f,x))
P=1-4*a*x+16*c*x**2
# L_3 = th^3 - 2x(2th+1)(a th^2+a th+b) + 4c x^2 (th+1)(2th+1)(2th+3); coefficients of th^k:
T=sp.symbols('T')
L=sp.expand(T**3-2*x*(2*T+1)*(a*T**2+a*T+b)+4*c*x**2*(T+1)*(2*T+1)*(2*T+3))
co=[sp.expand(L.coeff(T,k)) for k in range(4)]
assert sp.simplify(co[3]-P)==0 and sp.simplify(co[2]-sp.Rational(3,2)*th(P))==0
# companion system th y = M y for y=(Y,thY,th^2Y): th^3 Y = -(co0 Y+co1 thY+co2 th^2Y)/P
M=sp.Matrix([[0,1,0],[0,0,1],[-co[0]/P,-co[1]/P,-co[2]/P]])
j00=sp.Function('j00')(x)
J=sp.Matrix([[j00,th(P)/2,P],[th(P)/2,-P,0],[P,0,0]])
E_=(J.applyfunc(th)+M.T*J+J*M).applyfunc(sp.simplify)
sol=sp.solve([E_[0,1],E_[1,0]],j00,dict=True)
print('j00 =',sol)
E2=E_.subs(sol[0]).applyfunc(lambda e: sp.simplify(e.doit()))
print('residual matrix:',E2)
print('det J =',sp.factor(J.subs(sol[0]).det()))
