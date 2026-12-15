"""(A1) for (10,3,9): exact Green identification V = -(1/3) G^eps(., u_+).  mpmath only.
Checks (2026-12-15):
 1. closed forms: x = t/(1+9t)^2, F = E(1+9t), theta_q t = t E S with S^2 = 1+14t+81t^2,
    t = eta(3t)^4 eta(6t)^4/(eta(t)^4 eta(2t)^4), E = eta(t)^3 eta(2t)^3/(eta(3t) eta(6t)) (to q^40, see a1_series below);
 2. Laurent coefficients of g = 2 F theta_q x at u_+ = 1/2 + i/(2 sqrt3): a_-2 = 1/(6 pi^2), a_-1 = i/(sqrt3 pi^2);
 3. Atkin-Lehner defects Phi|W_Q - eps_Q Phi (Q = 2, 3, 6) and cocycles of parabolic generators at 0, 1/2, 1/3 lie in
    i R[tau]_{<=2} (real parts < 1e-16), as Theorem thm:A1 proves.
Results: W6 defect 0; W2 = i(4 pi^2/sqrt3)(tau^2 - 2tau/3 + 1/6); W3 = i(4 pi^2/sqrt3)(tau^2 + 2tau/3 + 1/6)."""
import mpmath as mp, sys
from fractions import Fraction as Fr
def SERIES(NT=40,a=10,b=3,c=9):
    def mul(x,y): return (x[0]*y[0], x[0]*y[1]+x[1]*y[0])
    R=[(Fr(0),Fr(0)),(Fr(1),Fr(0))]
    for n in range(1,NT+1):
        m0=Fr(n-1)
        t1=mul(mul((Fr(2*(2*n-1)),Fr(4)),(a*m0**2+a*m0+b,2*a*m0+a)),R[n])
        t2=mul(mul((4*c*m0,4*c),(4*m0**2-1,8*m0)),R[n-1])
        num=(t1[0]-t2[0],t1[1]-t2[1]); d=(Fr(n),Fr(1)); d3=mul(mul(d,d),d)
        R.append(mul(num,(1/d3[0],-d3[1]/d3[0]**2)))
    u=[R[n+1][0] for n in range(NT+1)]; w=[R[n+1][1] for n in range(NT+1)]
    def pm(A,B):
        C=[Fr(0)]*(NT+1)
        for i,x_ in enumerate(A):
            if x_:
                for j in range(NT+1-i): C[i+j]+=x_*B[j]
        return C
    def pinv(A):
        B=[Fr(0)]*(NT+1); B[0]=1/A[0]
        for n in range(1,NT+1): B[n]=-sum(A[k]*B[n-k] for k in range(1,n+1))/A[0]
        return B
    r=pm(w,pinv(u)); E=[Fr(1)]+[Fr(0)]*NT; dr=[k*r[k] for k in range(NT+1)]
    for n in range(1,NT+1): E[n]=sum(dr[k]*E[n-k] for k in range(1,n+1))/n
    qX=[Fr(0)]+E[:NT]
    def comp(A,B):
        res=[Fr(0)]*(NT+1); P=[Fr(1)]+[Fr(0)]*NT
        for k in range(NT+1):
            if A[k]: res=[res[i]+A[k]*P[i] for i in range(NT+1)]
            P=pm(P,B)
        return res
    x=[Fr(0),Fr(1)]+[Fr(0)]*(NT-1)
    for n in range(2,NT+1): x[n]-=comp(qX,x)[n]
    return u,w,x
u,w,x=SERIES()
NT=40
# g q-series coefficients: g = 2 F theta_q x, F=sum u_n x^n
def pmul(A,B):
    C=[Fr(0)]*(NT+1)
    for i,a_ in enumerate(A):
        if a_==0: continue
        for j in range(NT+1-i): C[i+j]+=a_*B[j]
    return C
def compose(A,B):
    res=[Fr(0)]*(NT+1); P=[Fr(0)]*(NT+1); P[0]=Fr(1)
    for k in range(NT+1):
        if A[k]: res=[res[i]+A[k]*P[i] for i in range(NT+1)]
        P=pmul(P,B)
    return res
Fq=compose(u,x); thx=[k*x[k] for k in range(NT+1)]
G=[2*c_ for c_ in pmul(Fq,thx)]
Gm=[mp.mpf(c_.numerator)/c_.denominator for c_ in G]
print('g coeffs',[str(c_) for c_ in G[:8]])
I=mp.mpc(0,1); tpi=2*mp.pi*I
def eta(tau,N=None):
    q=mp.exp(tpi*tau)
    p=mp.mpf(1); n=1
    while True:
        qn=q**n; p*=(1-qn); n+=1
        if abs(qn)<mp.mpf(10)**(-mp.mp.dps-5): break
    return mp.exp(tpi*tau/24)*p
def E2(tau):
    q=mp.exp(tpi*tau); s=0; n=1
    while True:
        qn=q**n; term=n*qn/(1-qn); s+=term; n+=1
        if abs(qn)*n<mp.mpf(10)**(-mp.mp.dps-5): break
    return 1-24*s
def gfun(tau):
    e1,e2,e3,e6=eta(tau),eta(2*tau),eta(3*tau),eta(6*tau)
    t=(e3*e6)**4/(e1*e2)**4
    dlogt=(12*E2(3*tau)+24*E2(6*tau)-4*E2(tau)-8*E2(2*tau))/24
    tht=t*dlogt
    Ff=e1**3*e2**3/(e3*e6)*(1+9*t)
    thx=tht*(1-9*t)/(1+9*t)**3
    return 2*Ff*thx

p0=(mp.zeta(2,mp.mpf(1)/3)-mp.zeta(2,mp.mpf(2)/3))/9/2
YT=mp.mpf('0.7')
def tail(tau1,k):
    q1=mp.exp(tpi*tau1)
    return sum(Gm[n]*q1**n*mp.factorial(k)/(-tpi*n)**(k+1) for n in range(1,NT+1))
def Phi(tau):
    tau1=mp.mpc(tau.real,YT)
    seg=mp.quad(lambda y: gfun(tau+I*y)*(I*y)**2*I,mp.linspace(0,YT-tau.imag,4))
    d=tau1-tau
    return -(tpi**3)/2*(seg+tail(tau1,2)+2*d*tail(tau1,1)+d**2*tail(tau1,0))-p0
uu=mp.mpf(1)/2+I/(2*mp.sqrt(3)); Np=200; r=mp.mpf('0.03')
pts=[r*mp.exp(2*mp.pi*I*j/Np) for j in range(Np)]; gv=[gfun(uu+s) for s in pts]
ak=lambda k: sum(gv[j]*pts[j]**(-k) for j in range(Np))/Np
print('a_-2*6pi^2 =',mp.nstr(ak(-2)*6*mp.pi**2,15),' a_-1*sqrt3*pi^2 =',mp.nstr(ak(-1)*mp.sqrt(3)*mp.pi**2,15))
def slash(F,M,tau,k):
    A,B,C,D=M; det=A*D-B*C
    return mp.mpf(det)**(mp.mpf(k)/2)*(C*tau+D)**(-k)*F((A*tau+B)/(C*tau+D))
tests={'W2':((2,-1,6,-2),-1,mp.mpc('0.36','0.27')),
       'W3':((3,1,6,3),1,mp.mpc('-0.45','0.25')),
       'W6':((0,-1,6,0),-1,mp.mpc('0.03','0.40')),
       'P0':((1,0,-6,1),1,mp.mpc('0.17','0.20')),
       'P12':((-5,3,-12,7),1,mp.mpc('0.57','0.13')),
       'P13':((-5,2,-18,7),1,mp.mpc('0.37','0.15'))}
mp.mp.dps=20
which=sys.argv[1:] or list(tests)
for name in which:
    M,eps,base=tests[name]
    hs=[mp.mpc(0,0),mp.mpc('0.02',0),mp.mpc(0,'0.02'),mp.mpc('-0.015','0.01')]
    taus=[base+h for h in hs]
    Ds=[slash(Phi,M,t,-2)-eps*Phi(t) for t in taus]
    A=mp.matrix([[t**2,t,1] for t in taus[:3]]); cf=mp.lu_solve(A,mp.matrix(Ds[:3]))
    res=Ds[3]-(cf[0]*taus[3]**2+cf[1]*taus[3]+cf[2])
    Mi=[(M[0]*t+M[1])/(M[2]*t+M[3]) for t in taus]
    print(name,'min Im(M tau)=',mp.nstr(min(z.imag for z in Mi),3),'coeffs',[mp.nstr(c_,10) for c_ in cf],'check',mp.nstr(abs(res),3),flush=True)
