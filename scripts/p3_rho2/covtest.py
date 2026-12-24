"""K_0(2)-covariance of the Siegel-Weil section of Char(lattice): Phi0(x/(1+2x)) = chi(j)|j|_F Phi0(x)."""
import numpy as np, sys, random
from fractions import Fraction as Fr
def run(M1,M2,d,e=5,trials=40,r=2,seed=3):
    M1=[[int(x) for x in rr] for rr in M1]; M2=[[int(x) for x in rr] for rr in M2]
    N=2**e; R=np.arange(N); V=[t.ravel() for t in np.meshgrid(R,R,R,R,indexing='ij')]
    def qf(M): return sum(M[i][j]*V[i]*V[j] for i in range(4) for j in range(4) if M[i][j])//2
    Q1=qf(M1); Q2=qf(M2)
    def toN(a):
        a=Fr(a); nn,dd=a.numerator,a.denominator; k=0
        while dd%2==0: dd//=2;k+=1
        M=N*2**8; val=(nn*pow(dd,-1,M))%M; t=val*N; assert t%(2**k)==0; return (t//2**k)%N
    def P(a,b): return np.exp(2j*np.pi*((Q1*toN(a)+Q2*toN(b))%N)/N).mean()
    def mob(a,b):
        c0=1+r*a; c1=r*b; den=c0*c0-d*c1*c1; return (a*c0-b*c1*d)/den,(b*c0-a*c1)/den,den
    def ca(nrm):
        x=Fr(nrm); nn,dd=x.numerator,x.denominator; k=0
        while nn%2==0: nn//=2;k+=1
        while dd%2==0: dd//=2;k-=1
        return (-1)**k*2.0**(-k)
    def dp(x):
        dd=Fr(x).denominator;k=0
        while dd%2==0: dd//=2;k+=1
        return k
    random.seed(seed); bad=0; tot=0
    for _ in range(trials):
        a=Fr(random.randrange(32),random.choice([1,2,4,8])); b=Fr(random.randrange(32),random.choice([1,2,4,8]))
        a2,b2,nj=mob(a,b)
        if max(dp(a2),dp(b2),dp(a),dp(b))>e-2: continue
        tot+=1
        if abs(P(a2,b2)-ca(nj)*P(a,b))>1e-9: bad+=1
    return bad,tot
if __name__=='__main__':
    import neigh, hist as H0
    for z in ('-1/12','1/100'):
        d={'-1/12':3,'1/100':6}[z]
        M1,M2,_=H0.forms(z); print(z,'L_2:',run(M1,M2,d))
        for name,basis in [('O_E',None),('O_F+2O_E',[[1,0,0,0],[0,1,0,0],[0,0,2,0],[0,0,0,2]])]:
            A,B,_=neigh.forms(z,basis=basis); print(z,name,run(A,B,d))
