import sympy as sp
n=sp.symbols('n',positive=True,integer=True)
f=sp.factorial
Q4=lambda N,K: 6*K**2*N**2-9*K**2*N-6*K**2-14*K*N**3-5*K*N**2+14*K*N+5*K+8*N**4+15*N**3+5*N**2-3*N-1
t1=sp.Rational(3,4)*(n+2)*f(2*n+2)**2/(f(n+3)*f(n+1)**3)
t2=sp.Rational(3,4)*(n+1)*f(2*n)**2/(f(n+2)*f(n)**3)
t3=(n+3)*f(2*n+2)*f(2*n+3)/(8*f(n+5)*f(n+1)**3)
t4=(n+4)*f(2*n+4)*f(2*n+5)/(8*f(n+6)*f(n+2)**3)
R4=2*(n+2)**2*(n+6)*Q4(n,n+2)/((n+4)*(2*n+5))
B=(2*n+1)*(14*n**2+14*n+6); Cc=n*(192*n**2-12)
LS=sp.Rational(2,3)*(R4*t4+B*t1-Cc*(t2+t3))
t0=3*n*f(2*n)*f(2*n-1)/f(n)**4
target=sp.Rational(4,3)*Q4(n,0)*t0/(n+1)**3
print(sp.simplify(sp.combsimp(LS/target)))
for nn in range(1,8): print(nn, LS.subs(n,nn), target.subs(n,nn))
