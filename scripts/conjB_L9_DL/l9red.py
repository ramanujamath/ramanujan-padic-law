import sympy as sp, pickle, sys
R=sp.Rational
P,J,X,N,v,q,B,Qs=sp.symbols('P J X N v q B Q')
A0,A1,A2,A11,A12,A22,A3,A4,B0,B1,B2,C0,kap=sp.symbols('A0 A1 A2 A11 A12 A22 A3 A4 B0 B1 B2 C0 kappa')
lam,a,b,c=3,9,3,27
def tr(e,d=4):
    e=sp.expand(e); return sp.expand(sum(e.coeff(P,i)*P**i for i in range(d)))
phi=lambda y:y**3-y
RS=1-X*P/3*(A0+P*(-X*A1-3*J*A2)+P**2*(X**2*A11/2+3*X*J*A12+9*J**2*A22/2-X**2*A3/2+3*J**2*A4/2)) \
   +P**2*X*(X-1)/3*(B0+P*(-X*B1-3*J*B2)) - P**3*X*(X-1)*(X-2)*C0/6
def Pb_of(rs):
    Jac=1-P**3*B/3*((phi(3*J+X)-phi(v))/3-phi(X)/3-(phi(J)-phi(v/3)))
    qp=sum(sp.expand_func(sp.binomial(X,i))*(P*Qs)**i for i in range(4))
    e=sp.expand(tr(Jac*qp*rs).subs(J,(N-X)/3)); Pb={}; rem=e
    for bb in range(3,-1,-1):
        cb=sp.Poly(rem,X).coeff_monomial(X**bb) if bb>0 else rem
        Pb[bb]=sp.expand(cb); rem=sp.expand(rem-cb*sp.expand_func(sp.ff(X,bb)))
    return Pb
if __name__=='__main__':
    Pb=Pb_of(RS)
    coef={bb:sp.expand(Pb[bb]*sp.expand_func(sp.ff(N,bb))*lam**bb) for bb in Pb}
    Tm,Tm1=sp.symbols('Tm Tm1')
    Tm2=((a*(N-1)*N+b)*Tm1-N**2*Tm)/(c*(N-1)**2)
    Tm3=((a*(N-2)*(N-1)+b)*Tm2-(N-1)**2*Tm1)/(c*(N-2)**2)
    ex=sp.expand(coef[0]*Tm+coef[1]*Tm1+coef[2]*Tm2+coef[3]*Tm3)
    A_,B_=sp.together(ex.coeff(Tm)),sp.together(ex.coeff(Tm1))
    h=sp.Symbol('h'); al=sp.symbols('al0:4')
    nA,dA=sp.fraction(A_); nB,dB=sp.fraction(sp.together(B_*2*(2*N-1)/N))
    condA=sp.Poly(tr(nA+kap*P**3*v**3*dA-(1+h*P**3*(N**3-v**3))*dA),N).all_coeffs()
    condB=sp.Poly(tr(nB-sum(al[i]*N**i for i in range(4))*dB),N).all_coeffs()
    pickle.dump((condA,condB,Pb),open('l9red.pkl','wb'))
    print('P3 =',sp.factor(Pb[3]))
    for i,x in enumerate(condA): print('A',i,sp.factor(x.subs(v,0)))
