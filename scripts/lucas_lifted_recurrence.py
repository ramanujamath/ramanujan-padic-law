"""Lifted recurrence for the Zagier sequence u: u_{(m+1)p} = rho_p(mp) u_{mp} + tau_p(mp) u_{mp-1} (exact);
prints v_p(rho_p(mp) - (a m^2+a m+b)/(m+1)^2) and v_p(tau_p(mp) u_{mp-1} + c m^2/(m+1)^2 u_{(m-1)p}). Route to (L1)."""
import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from anomaly_second_solution import zag, FAMS
def vp(x,p):
    x=Fr(x)
    if x==0: return 99
    k=0;n,d=x.numerator,x.denominator
    while n%p==0: n//=p;k+=1
    while d%p==0: d//=p;k-=1
    return k
def shifted(a,b,c,v,K,init):
    # solve (n+v)^2 w_n = (a m^2 + a m + b) w_{n-1} - c m^2 w_{n-2}, m=n+v-1 ; w_{-1},w_0 = init
    w={-1:Fr(init[0]),0:Fr(init[1])}
    for n in range(1,K+1):
        m=n+v-1
        w[n]=((a*m*m+a*m+b)*w[n-1]-c*m*m*w[n-2])/Fr((n+v)**2)
    return w
for nm,(a,b,c) in list(FAMS.items())[:4]:
    p=13
    for m in range(1,4):
        v=m*p
        rho=shifted(a,b,c,v,p,(0,1))[p]; tau=shifted(a,b,c,v,p,(1,0))[p]
        stepA=Fr(a*m*m+a*m+b,(m+1)**2); stepC=Fr(-c*m*m,(m+1)**2)
        u=zag(a,b,c,(m+2)*p)
        print(nm,'m',m,'v_p(rho_p(mp) - A(m)/(m+1)^2)=',vp(rho-stepA,p),' v_p(tau)=',vp(tau,p),' v_p(u_{mp-1})=',vp(u[m*p-1],p),
              ' v_p(tau*u_{mp-1} - stepC*u_{(m-1)p})=',vp(tau*u[m*p-1]-stepC*u[(m-1)*p],p))
