"""rem:L8laws(2): no creative-telescoping certificate (1+6n)(s_n - kappa v_n)z^n = Delta(R1 s_n + R2 s_{n-1} + R3 v_n) z^n, deg R_i <= 5, for L8 at 1/64."""
import sympy as sp
from fractions import Fraction as Fr
a,b,c=12,4,32; z=sp.Rational(1,64); A,B=1,6
N=40
def seq(y0,y1):
    y=[sp.Integer(y0),sp.Integer(y1)]
    for n in range(2,N+3):
        P=2*(2*n-1)*(a*(n-1)**2+a*(n-1)+b); Q=4*c*(n-1)*(2*n-3)*(2*n-1)
        y.append((P*y[n-1]-Q*y[n-2])/sp.Integer(n**3))
    return y
v=seq(1,2*b); s=seq(0,1)
n=sp.Symbol('n')
for d in range(0,6):
    cs=sp.symbols('c0:%d'%(3*(d+1)+1))
    R1=sum(cs[i]*n**i for i in range(d+1)); R2=sum(cs[d+1+i]*n**i for i in range(d+1)); R3=sum(cs[2*d+2+i]*n**i for i in range(d+1)); kap=cs[-1]
    eqs=[]
    for m in range(1,N):
        lhs=(A+B*m)*s[m]*z**m-kap*(A+B*m)*v[m]*z**m
        rhs=(R1.subs(n,m+1)*s[m+1]+R2.subs(n,m+1)*s[m]+R3.subs(n,m+1)*v[m+1])*z**(m+1)-(R1.subs(n,m)*s[m]+R2.subs(n,m)*s[m-1]+R3.subs(n,m)*v[m])*z**m
        eqs.append(sp.expand(lhs-rhs))
    sol=sp.solve(eqs,cs,dict=True)
    print(d,'solutions:',sol[:1] if sol else None, flush=True)
    if sol and any(v_!=0 for v_ in sol[0].values()): break
