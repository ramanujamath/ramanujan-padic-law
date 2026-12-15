"""Checks 2Q(lam_perp)/Q(lam)-1 = cosh d(z1, lam z2) for the plane w(z1,z2) of Bruinier-Li-Yang (2.46),
and (1/3) t^2 F(2,2;4;t) = 4 Q_1(2/t-1). mpmath only."""
from mpmath import mp, mpc, mpf, matrix, hyp2f1, log, acosh, re, im
mp.dps=30
def B(x,y): return x[0][0]*y[1][1]+x[1][1]*y[0][0]-x[0][1]*y[1][0]-x[1][0]*y[0][1]
def Qn(x): return B(x,x)/2
def proj_perp_norm(lam,z1,z2):
    X=[[z1,-z1*z2],[1,-z2]]
    R=[[re(a) for a in r] for r in X]; I=[[im(a) for a in r] for r in X]
    G=matrix([[B(R,R),B(R,I)],[B(I,R),B(I,I)]])
    v=matrix([B(lam,R),B(lam,I)])
    c=mp.inverse(G)*v
    Qz=(c.T*G*c)[0]/2
    return Qn(lam)-Qz, G
def mob(M,z): return (M[0][0]*z+M[0][1])/(M[1][0]*z+M[1][1])
def coshd(a,b): return 1+abs(a-b)**2/(2*im(a)*im(b))
z1=mpc('0.13','0.71'); z2=mpc('-0.31','0.44')
for M in ([[1,0],[0,1]],[[1,1],[6,7]],[[2,-1],[6,-2]],[[3,1],[6,3]],[[0,-1],[6,0]]):
    lam=[[mpf(M[0][0]),mpf(M[0][1])],[mpf(M[1][0]),mpf(M[1][1])]]
    det=Qn(lam); qp,G=proj_perp_norm(lam,z1,z2)
    x=2*qp/det-1
    adj=[[M[1][1],-M[0][1]],[-M[1][0],M[0][0]]]
    print(M,'2Qperp/Q-1=',mp.nstr(x,12),' cosh d(z1,Mz2)=',mp.nstr(coshd(z1,mob(M,z2)),12),' cosh d(z2,Mz1)=',mp.nstr(coshd(z2,mob(M,z1)),12), ' cosh d(z1,adjM z2)=',mp.nstr(coshd(z1,mob(adj,z2)),12))
print('Gram signature check', G)
# hypergeometric identity: (1/6) t^2 F(2,2;4;t) vs 2 Q_1(2/t-1)
Q1=lambda x: x/2*log((x+1)/(x-1))-1
for t in (mpf('0.3'),mpf('0.8')):
    print(t, mp.nstr(t**2*hyp2f1(2,2,4,t)/3,15), mp.nstr(4*Q1(2/t-1),15))
