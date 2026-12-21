# High-precision G_4 = -2 sum_{Gamma0(4)/pm} Q1(cosh d) at CM pairs, via G = Im(Phi'+i Phi/y)/(16 pi^3) + c0/y,
# Phi = D^{-3} g, g = R2R0 G(., w) = theta^8 h (a+bh)/((h-h_w)^2 (h+16)) (S_4(Gamma0(4)) = 0).
import math, sys
from mpmath import mp, mpf, mpc, pi, exp, sqrt, quad, inf, zeta, besselk, gamma, log, nstr
mp.dps = int(sys.argv[1]) if len(sys.argv)>1 else 60
N = int(sys.argv[2]) if len(sys.argv)>2 else 400
def mul(a,b):
    c=[mpf(0)]*N
    for i,x in enumerate(a):
        if x==0: continue
        for j in range(N-i): c[i+j]+=x*b[j]
    return c
def inv(a):
    b=[mpf(0)]*N; b[0]=1/a[0]
    for n in range(1,N):
        s=mpf(0)
        for k in range(1,n+1): s+=a[k]*b[n-k]
        b[n]=-s*b[0]
    return b
def powser_eta(m, e):  # prod (1-q^{m n})^e as series
    s=[mpf(0)]*N; s[0]=mpf(1)
    # use log/exp-free: multiply e times (1-q^{mn}) for |e|; for negative use inverse
    base=[mpf(0)]*N; base[0]=mpf(1)
    for n in range(1, N):
        if m*n>=N: break
        f=[mpf(0)]*N; f[0]=mpf(1); f[m*n]=mpf(-1)
        base=mul(base,f)
    r=[mpf(0)]*N; r[0]=mpf(1)
    bb = base if e>0 else inv(base)
    for _ in range(abs(e)): r=mul(r,bb)
    return r
# h = q^{-1} * H(q), H = prod(1-q^n)^8 (1-q^{4n})^{-8}
Hs = mul(powser_eta(1,8), powser_eta(4,-8))
th=[mpf(0)]*N
for n in range(-40,41):
    if n*n<N: th[n*n]+=1
th2=mul(th,th); th4=mul(th2,th2); th8=mul(th4,th4)
def ev(ser, q, deriv=0):
    s=mpc(0); qn=mpc(1)
    for n,c in enumerate(ser):
        s+= c*(n**deriv)*qn; qn*=q
    return s
def hfun(tau):  # h, h', h'' (d/dtau)
    q=exp(2j*pi*tau); tp=2j*pi
    H0=ev(Hs,q); H1=ev(Hs,q,1); H2=ev(Hs,q,2)  # D^k H with D=q d/dq
    # h = q^{-1}H : D h = q^{-1}(DH - H); D^2 h = q^{-1}(D^2H -2DH + H)
    h=H0/q; Dh=(H1-H0)/q; D2h=(H2-2*H1+H0)/q
    return h, tp*Dh, tp*tp*D2h
def thfun(tau):
    q=exp(2j*pi*tau); tp=2j*pi
    return ev(th8,q), tp*ev(th8,q,1)
def build_g(w):
    hw,h1,h2s = hfun(w); h2=h2s/2
    T0,T1 = thfun(w)
    # N(tau) = theta^8 h (a+bh)/(h+16) ; expansions to first order in eps
    def Nparts(a,b):
        n0 = T0*hw*(a+b*hw)/(hw+16)
        # derivative of N wrt tau at w
        dh=h1
        f = lambda hh: hh*(a+b*hh)/(hh+16)
        fp = lambda hh: ((a+2*b*hh)*(hh+16) - hh*(a+b*hh))/(hh+16)**2
        n1 = T1*f(hw) + T0*fp(hw)*dh
        return n0,n1
    def coeffs(a,b):
        n0,n1=Nparts(a,b)
        cm2=n0/h1**2; cm1=(n1-2*n0*h2/h1)/h1**2
        return cm2,cm1
    target=(mpf(4), -8/(w-w.conjugate()))
    A=coeffs(1,0); B=coeffs(0,1)
    # solve a*A + b*B = target
    det=A[0]*B[1]-A[1]*B[0]
    a=(target[0]*B[1]-target[1]*B[0])/det
    b=(A[0]*target[1]-A[1]*target[0])/det
    return hw,a,b
def gseries(hw,a,b):
    # u = 1/h = q * inv(H) ; R = h(a+bh)/((h-hw)^2(h+16)) = (a u + b) u /((1-hw u)^2 (1+16u)) as series in q
    u=[mpc(0)]*N
    iH=inv(Hs)
    for n in range(N-1): u[n+1]=iH[n]
    one=[mpc(0)]*N; one[0]=mpc(1)
    num=[ (a*u[n] + (b if n==0 else 0)) for n in range(N)]
    num=mul(num,u)
    d1=[one[n]-hw*u[n] for n in range(N)]
    den=mul(mul(d1,d1),[one[n]+16*u[n] for n in range(N)])
    R=mul(num,inv(den))
    return mul(th8,R)
def C0const():
    v=mpf(1); y=mpf(5)
    def Q1(x):
        if x<10: return x/2*log((x+1)/(x-1))-1
        z=1/(x*x); t=mpf(0); p=z; k=1
        while True:
            term=p/(2*k+1); t+=term
            if abs(term)<mpf(10)**(-mp.dps-10): break
            p*=z; k+=1
        return t
    f=lambda x: Q1(1+(x*x+(y-v)**2)/(2*y*v))
    return quad(f,[-inf,-10,0,10,inf])*y/v**2
def Zt(tau,s):  # sum' Im(tau)^s/|m tau+n|^{2s}, s=2
    x,y=tau.real,tau.imag
    tot=2*zeta(2*s)*y**s + 2*sqrt(pi)*gamma(s-mpf(1)/2)*zeta(2*s-1)/gamma(s)*y**(1-s)
    S=mpf(0)
    for n in range(1,400):
        sig=sum(mpf(d)**(1-2*s) for d in range(1,n+1) if n%d==0)
        t=n**(s-mpf(1)/2)*sig*besselk(s-mpf(1)/2,2*pi*n*y)*mp.cos(2*pi*n*x)
        S+=t
        if abs(t)<mpf(10)**(-mp.dps-5): break
    return tot + 8*pi**s/gamma(s)*sqrt(y)*S
def Einf(w):  # sum over Gamma_inf\Gamma0(4)/pm of Im(gamma w)^2
    s=2
    zz=1/(zeta(2*s)*(1-mpf(2)**(-2*s)))
    return ( zz*mpf(4)**(-s)*Zt(4*w,s) - zz*mpf(2)**(-2*s)*mpf(2)**(-s)*Zt(2*w,s) )/2
CC=None
def G4(U,w):
    global CC
    if CC is None: CC=C0const()
    hw,a,b=build_g(w)
    g=gseries(hw,a,b)
    q=exp(2j*pi*U); y=U.imag
    Phi=mpc(0); dPhi=mpc(0); qn=q
    for n in range(1,N):
        Phi+=g[n]*qn/mpf(n)**3; dPhi+=g[n]*qn/mpf(n)**2; qn*=q
    dPhi*=2j*pi
    W=dPhi+1j*Phi/y
    c0=-2*CC*Einf(w)
    return W.imag/(16*pi**3) + c0/y, g, (hw,a,b)
if __name__=='__main__':
    t3=1j*sqrt(mpf(3)/2); te=1j/sqrt(mpf(2))
    print('C0 =',nstr(C0const(),30))
    val,g,info=G4(t3,te)
    print('G4(P1) =',nstr(val,mp.dps-5))
    print('h_w,a,b =',[nstr(x,15) for x in info])
    print('g coeffs',[nstr(g[n],10) for n in range(6)])
