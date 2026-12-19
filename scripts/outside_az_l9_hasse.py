import sympy as sp
t=sp.symbols('t')
def seq(a,b,c,d,N):
    out=[1]
    for n in range(N):
        out.append(sp.Rational((2*n+1)*(a*n*n+a*n+b)*out[-1]-n*(c*n*n+d)*(out[-2] if n>0 else 0),(n+1)**3))
    return out
for p in (7,11,13,17):
    vA=seq(14,6,192,-12,p); vL=seq(18,6,432,-108,p)
    HA=sum((sp.Integer(vA[k])%p)*(t*(1-t)/4)**k for k in range(p))
    HL=sum((sp.Integer(vL[k])%p)*(-t*(1-t)**2/(4*(1-3*t)**2))**k for k in range(p))
    expr=sp.together(HA-(1-3*t)**(p-1)*HL)
    num=sp.Poly(sp.numer(expr),t)
    print(p,'H_AZ(x) == (1-3t)^(p-1) H_L9(w) mod p:', all(sp.Integer(cf)%p==0 for cf in num.all_coeffs()))
