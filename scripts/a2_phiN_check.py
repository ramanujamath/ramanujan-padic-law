# Usage: python3 scripts/a2_phiN_check.py A data/anomalous/F0_<Delta>_<d1>.sobj "W=...; Wp=..." [nx ny]   (SageMath + mpmath)
# e.g. 8 data/anomalous/F0_-8_21.sobj "W=mp.sqrt(6)-16; Wp=-mp.sqrt(6)-16"
# Numerically evaluate Phi_{N_Delta}(F0) = reg int_F <F0, theta_N> dmu  (theta_N = v * sum e(Q(x) taubar)), compare with 36 log|W/W'|
from sage.all import *
import mpmath as mp
mp.mp.dps=30
import sys
A=int(sys.argv[1]); F0=load(sys.argv[2]); WW=sys.argv[3]
GN=matrix(QQ,[[-2,-3],[-3,-6]])
def QNd(y): y=vector(QQ,y); return (y*GN*y)/2/A
def fm(x): x=QQ(x); return x-A*floor(x/A)
# theta_P coefficients: r(n,nu) for P=N_Delta(-1): exponent -Q_Nd(x), x in nu + A Z^2 (y-coordinates)
B=40
rcount={}
for y in F0.keys():
    d={}
    for a in range(-B,B+1):
        for b in range(-B,B+1):
            yy=(y[0]+A*a,y[1]+A*b); e=-QNd(yy)
            if e<=40: d[e]=d.get(e,0)+1
    rcount[y]=d
# sanity: bound B big enough: max exponent kept 40 requires |coords| <= ~?
def g(x,yv):
    tau=mp.mpc(x,yv)
    tot=mp.mpc(0)
    for ykey,comp in F0.items():
        Fv=mp.fsum(mp.mpf(int(c))*mp.exp(2j*mp.pi*float(e)*tau) if False else mp.mpf(int(c))*mp.expjpi(2*mp.mpf(e.numerator())/e.denominator()*tau) for e,c in comp.items())
        th=mp.fsum(mp.mpf(cnt)*mp.expjpi(-2*mp.mpf(e.numerator())/e.denominator()*mp.conj(tau)) for e,cnt in rcount[ykey].items())
        tot+=Fv*mp.conj(th)*0+Fv*th
    return tot
# NOTE: theta_N(tau)=v*sum e(Q(x) taubar) with Q negative -> sum e(-|Q| taubar) = sum exp(-2 pi i |Q| taubar); we used expjpi(-2 e conj(tau)) = e(-e taubar)
# integrand dmu: <F0,theta_N> dx dy / v^2 = g * v * dx dy / v^2 = g dx dy / v
xs,wx=zip(*[(mp.mpf(a),mp.mpf(b)) for a,b in zip(*mp.calculus.quadrature.GaussLegendre(mp.mp).calc_nodes(6,mp.mp.prec)[0:0] or [[],[]])]) if False else (None,None)
def gl(n):
    import numpy
    xx,ww=numpy.polynomial.legendre.leggauss(n)
    return [mp.mpf(float(v)) for v in xx],[mp.mpf(float(v)) for v in ww]
nx,ny=int(sys.argv[4]) if len(sys.argv)>4 else 48, int(sys.argv[5]) if len(sys.argv)>5 else 32
X,WX=gl(nx); Y,WY=gl(ny)
I1=mp.mpc(0)
for xi,wxi in zip(X,WX):
    x=xi/2; wxx=wxi/2
    y0=mp.sqrt(1-x*x); h=(1-y0)/2
    for yj,wyj in zip(Y,WY):
        yv=y0+h*(yj+1)
        I1+=wxx*wyj*h*g(x,yv)/yv
# tail y>=1: sum_nu sum_{n>0} c(n,nu) r(n,nu) E1(4 pi n)
I2=mp.mpf(0)
for ykey,comp in F0.items():
    for e,c in comp.items():
        if e>0 and e in rcount[ykey]:
            I2+=int(c)*rcount[ykey][e]*mp.e1(4*mp.pi*mp.mpf(e.numerator())/e.denominator())
I=I1+I2
exec(WW)
L=mp.log(abs(W/Wp))
print('I1=',I1); print('I2=',I2); print('Phi_N(F0)=',I)
print('36 log|W/W\'| =',36*L,'  ratio Phi/(log|W/W\'|)=',I.real/L)
