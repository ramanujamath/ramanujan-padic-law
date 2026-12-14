# Independent check of lem:lamexact: lambda = f0'/f0 + tau'/(2i Im tau) from eta quotients at Heegner points vs the closed formula.
from mpmath import *
mp.dps=40
def eta(tau,N=400):
    q=exp(2j*pi*tau); p=mpf(1)
    for n in range(1,N): p*=(1-q**n)
    return exp(2j*pi*tau/24)*p
def T(tau): return eta(tau)**4*eta(6*tau)**8/(eta(2*tau)**8*eta(3*tau)**4)
def F0(tau): return eta(2*tau)**6*eta(3*tau)/(eta(tau)**3*eta(6*tau)**2)
def run(tau0,ztar,A,B,poly):
    # newton for t(tau)=root of poly near
    tau=mpc(tau0)
    print('t(tau0)=',T(tau),'poly',poly(T(tau)))
    tt=T(tau); f=F0(tau)
    dt=diff(T,tau); df=diff(F0,tau)
    lam=(df/dt)/f + (1/dt)/(2j*tau.imag)
    x=lambda t: t*(1-t)*(1-9*t)/(1-9*t**2)**2
    xp=diff(x,tt)
    pred=-mpf(A)/B*xp/(2*ztar)+9*tt/(1-9*tt**2)
    print(' x(t)=',x(tt),' lam=',lam,' formula=',pred)
run((4+sqrt(-8+0j))/12, mpf(1)/100, 3,16, lambda t:81*t**2-90*t+1)
run((4+sqrt(-8+0j))/12+0, mpf(1)/100,3,16,lambda t:t*t-10*t+1)
print('---')
import itertools
def check_form(a,b,D,z,A,B):
    tau=(b+sqrt(mpc(D)))/(2*a)
    tt=T(tau); x=tt*(1-tt)*(1-9*tt)/(1-9*tt**2)**2
    print(a,b,D,' x=',chop(x,1e-25))
    if abs(x-z)<1e-20:
        f=F0(tau); dt=diff(T,tau); df=diff(F0,tau)
        lam=(df/dt)/f+(1/dt)/(2j*tau.imag)
        xp=diff(lambda u:u*(1-u)*(1-9*u)/(1-9*u**2)**2,tt)
        pred=-mpf(A)/B*xp/(2*z)+9*tt/(1-9*tt**2)
        print('   lam',chop(lam,1e-25),' formula',chop(pred,1e-25))
for (D,z,A,B) in [(-8,mpf(1)/100,3,16),(-72,mpf(1)/100,3,16),(-228,-mpf(1)/2700,253,1976),(-408,mpf(1)/39204,899,9520)]:
    for a in range(6,200,6):
        for b in range(0,2*a):
            if (b*b-D)%(4*a)==0:
                check_form(a,b,D,z,A,B)
                break
