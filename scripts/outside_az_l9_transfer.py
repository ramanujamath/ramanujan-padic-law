import sympy as sp
from fractions import Fraction as Fr
exec(open(__import__('os').path.join(__import__('os').path.dirname(__file__),'rho_outside.py')).read().split('def run(')[0])
t=sp.symbols('t')
N=12
def seq(a,b,c,d,N):
    out=[sp.Integer(1)]
    for n in range(N):
        out.append(sp.Rational((2*n+1)*(a*n*n+a*n+b)*out[-1]-n*(c*n*n+d)*(out[-2] if n>0 else 0),(n+1)**3))
    return out
vAZ=seq(14,6,192,-12,N)
for cz in (27,-27):
    vL=seq(18,6,16*cz,-4*cz,N)
    lhs=sp.series(sum(vAZ[n]*(t*(1-t)/4)**n for n in range(N)),t,0,N).removeO()
    rhs=sp.series(sum(vL[n]*(-t*(1-t)**2/(4*(1-3*t)**2))**n for n in range(N))/(1-3*t),t,0,N).removeO()
    print(cz, vL[:5], sp.expand(lhs-rhs)==0)
v=sp.symbols('v')
def tv(e):
    e=sp.expand(e); return sum(e.coeff(v,i)*v**i for i in range(3))
rA=deform(14,6,192,-12,N,1); rL=deform(18,6,432,-108,N,1)
def poly(r): return sum(sp.Rational(r[i].numerator,r[i].denominator)*v**i for i in range(3))
A=sum(poly(rA[n])*(t*(1-t)/4)**n for n in range(N))
fac=sp.exp(v*sp.log((1-t)/(1-3*t)**2))
B=sum(poly(rL[n])*(-t*(1-t)**2/(4*(1-3*t)**2))**n for n in range(N))*fac/(1-3*t)
d=sp.series(A-B,t,0,N).removeO()
print('deformed transfer identity:', all(tv(sp.expand(d).coeff(t,i))==0 for i in range(N)))
