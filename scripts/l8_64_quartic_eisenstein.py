"""L8 at x = 1/64: archimedean test of the quartic good-side law (rem:p3L8(6)) and of the Eisenstein constant (2026-12-19).

(1) Theorem c of the main paper (level 4): c L(2,chi) = -2 z A D_4(tau)/rho, D_4 = G(4tau) - G(tau).
    Calibrated on Rows 2, 3, 4 (c = -2, 1, -2).
(2) At the four Galois-conjugate roots t0 of 1024t^4-2048t^3+704t^2-64t+1 (where x(t0) = 1/64), with z0 = 64 y(t0),
    lambda = 16 t0 (1-4 t0), rho = 1-32 t0 + 128 t0^2, A = beta(t0): compare -2 z0 beta D_4(tau_sigma)/rho with
    sum_D alpha(t0) kappa_D(t0)/46 * L(2,chi_D), the archimedean shadow of the fitted p-adic law of rem:p3L8(6).
(3) On the x-line: h = F^2 sqrt(P) = -E4(q)/30 + 11E4(q^2)/30 - 22E4(q^4)/15 + 32E4(q^8)/15 (scripts/conjB_eisenstein_c.py),
    D_h = -8G(tau) + 22G(2tau) - 22G(4tau) + 8G(8tau); compare -6 L(2,chi_-4) with -2b z B D_h(tau_x)/sqrt(P(z)), b = 4.
"""
from mpmath import mp, mpf, mpc, sqrt, pi, zeta, gamma, besselk, exp, ellipk, polyroots, catalan, nsum, inf, re, im
mp.dps=30
def E2(tau):  # sum' y^2/|m tau+n|^4
    x,y=re(tau),im(tau); s=2
    t=2*zeta(4)*y**2 + 2*sqrt(pi)*gamma(s-mpf(1)/2)*zeta(2*s-1)/gamma(s)*y**(1-s)
    S=0
    for n in range(1,60):
        sig=sum(mpf(d)**(1-2*s) for d in range(1,n+1) if n%d==0)
        S+= 2*n**(s-mpf(1)/2)*sig*besselk(s-mpf(1)/2,2*pi*n*y)*mp.cos(2*pi*n*x)
    return t+4*pi**s*sqrt(y)/gamma(s)*S
G=lambda tau: E2(tau)/(4*pi**2)
D4=lambda tau: G(4*tau)-G(tau)
def tau_of_lambda(lam):
    lam=mpf(lam); shift=0
    if lam<0: lam=lam/(lam-1); shift=1
    if lam>1: raise ValueError
    tp=1j*ellipk(1-lam)/ellipk(lam)+shift   # standard tau', q=e^{pi i tau'}
    return tp/2
def Lchi(D,s=2):
    D=int(D); N=abs(D)
    from sympy import jacobi_symbol, kronecker_symbol
    return nsum(lambda n: kronecker_symbol(D,int(n))/n**s, [1,inf]) if False else sum(int(kronecker_symbol(D,n))*mpf(n)**(-s) for n in range(1,1)) 
from sympy import kronecker_symbol
def L2(D):
    N=abs(D); return sum(int(kronecker_symbol(D,a))*zeta(2,mpf(a)/N) for a in range(1,N))/N**2
# calibration rows 2,3,12 (s=2,ell=4)
for (A,z,D,c) in [(6,mpf(1)/4,-4,-2),(6,mpf(-1)/8,-8,1),(42,mpf(1)/64,-4,-2)]:
    rho=sqrt(1-z); lam=(1-rho)/2
    tau=tau_of_lambda(lam)
    print('calib',tau, -2*z*A*D4(tau)/(rho*L2(D)), 'expect',c)
# quartic point
r=polyroots([1024,-2048,704,-64,1],maxsteps=200,extraprec=60)
K={-4:[-384,5472,-20736,15360],-8:[360,-4992,16128,-4096],-3:[-585,6525,-12960,-1440],-24:[228,-2904,8448,-6912]}
for t in r:
    t=re(t)
    al=(32*t*t-1)*(11264*t**4-3840*t**3+192*t*t+24*t-1)/((32*t*t-16*t+1)*(32*t*t-8*t+1))
    be=6*(32*t*t-1)**2*(128*t*t-32*t+1)/((32*t*t-16*t+1)*(32*t*t-8*t+1))
    y=t*(1-4*t)*(1-8*t)**2; z=64*y; rho=1-32*t+128*t*t; lam=16*t*(1-4*t)
    tau=tau_of_lambda(lam)
    rhs=-2*z*be*D4(tau)/rho
    lhs=sum(al*sum(c[i]*t**i for i in range(4))/46*L2(D) for D,c in K.items())
    print(float(t),'tau',tau,'rhs',rhs,'lhs',lhs,'ratio',rhs/lhs)
    # also components
    print('   comps',[float(al*sum(c[i]*t**i for i in range(4))/46*L2(D)) for D,c in K.items()])
print('---- L8 x-line')
tau=tau_of_lambda(16*re(sorted([re(u) for u in r])[0])*(1-4*sorted([re(u) for u in r])[0]))
Dh=lambda tau: -8*G(tau)+22*G(2*tau)-22*G(4*tau)+8*G(8*tau)
z=mpf(1)/64; A=6; sP=sqrt(mpf(3)/8)
val=z*A*Dh(tau)/sP
print('tau',tau,'zA Dh/sqrtP',val,' -6G/val',-6*catalan/val,' -2G/val',-2*catalan/val, 'L2(-4)',L2(-4),catalan)
for k in [mpf(1)/2,2,mpf(1)/4,4]:
    print(k, -6*catalan/(z*A*Dh(k*tau)/sP))
