"""L8 at 1/64 and the 256 series on the common q-line: nome q = exp(i pi tau) of lambda/16 = t(1-4t).
Prints Im tau = sqrt(3/2) for x = 1/64 (CM field Q(sqrt-6)) and Im tau = sqrt 3 for y = 1/256 (Q(sqrt-3)),
and the norms of the algebraic factors at t0 (powers of 2; 1-8t0 a unit).  Run: python3 -I scripts/l8_64_cm_points.py"""
from mpmath import mp, mpf, findroot, log, pi
mp.dps=40
N=80
# numeric power series helpers
def mul(a,b): 
    c=[mpf(0)]*N
    for i in range(N):
        if a[i]:
            for j in range(N-i): c[i+j]+=a[i]*b[j]
    return c
def inv(a):
    b=[mpf(0)]*N; b[0]=1/a[0]
    for n in range(1,N): b[n]=-sum(a[k]*b[n-k] for k in range(1,n+1))/a[0]
    return b
def exp_(a):
    e=[mpf(0)]*N; e[0]=mpf(1); da=[k*a[k] for k in range(N)]
    for n in range(1,N): e[n]=sum(da[k]*e[n-k] for k in range(1,n+1))/n
    return e
def ev(a,x): return sum(c*x**i for i,c in enumerate(a))
# Zagier (12,4,32) frobenius
def zag():
    A=[mpf(1)];B=[mpf(0)];a,b,c=12,4,32
    for n in range(N-1):
        P0=a*n*n+a*n+b;P1=2*a*n+a;Q0=c*n*n;Q1=2*c*n
        rA=P0*A[n]-(Q0*A[n-1] if n else 0); rB=P0*B[n]+P1*A[n]-((Q0*B[n-1]+Q1*A[n-1]) if n else 0)
        An=rA/(n+1)**2; A.append(An); B.append((rB-2*(n+1)*An)/(n+1)**2)
    return A,B
def binom2():
    A=[mpf(1)];B=[mpf(0)]
    for n in range(N-1):
        P0=4*(2*n+1)**2;P1=16*(2*n+1);An=P0*A[n]/(n+1)**2;A.append(An);B.append((P0*B[n]+P1*A[n]-2*(n+1)*An)/(n+1)**2)
    return A,B
def tau_of(A,B,x0):  # q = x exp(B/A)
    return x0*mp.e**(ev(B,x0)/ev(A,x0))
A,B=zag()
# t0 for x=1/64: root near 0.01962
t0=findroot(lambda t: t*(1-4*t)*(1-8*t)-(1-32*t*t)**2/64, mpf('0.0196'))
qx=tau_of(A,B,t0)
# s for y=1/256: y = s(1-16s) -> s small root
s0=(1-mp.sqrt(1-mpf(64)/256))/32
A2,B2=binom2(); qy=tau_of(A2,B2,s0)
print('t0',t0,'q_x',qx,'q_y',qy)
print('log ratio', log(qy)/log(qx), 'qy/qx^2',qy/qx**2,'qx/qy^2',qx/qy**2)
print('Im tau_x', -log(qx)/pi, ' Im tau_y', -log(qy)/pi)
import sympy as sp
t=sp.symbols('t')
m=sp.expand(64*t*(1-4*t)*(1-8*t)-(1-32*t**2)**2)
for e in [t,1-4*t,1-8*t,1-32*t**2]:
    print('norm of', e, 'at t0:', sp.resultant(m,e,t)/sp.LC(sp.Poly(m,t))**sp.degree(e,t))
