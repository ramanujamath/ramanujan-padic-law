"""Is the neighbour section Phi^(2) (Whittaker values = W'(0,phi_2)/log2 on D) K_0(2)-invariant?
Test Phi2_0(x') = chi(j)|j|_F Phi2_0(x), x' = x/(1+2x), on x with small denominators, via Fourier inversion of rho2."""
import numpy as np, sys, random
from fractions import Fraction as Fr
from hist import hist
z=sys.argv[1]; n=int(sys.argv[2])
d={'-1/12':3,'1/100':6}[z]; od=0 if d==3 else 1; delta=2 if d==3 else 3; Dpar={'-1/12':1,'1/100':0}[z]
N=2**n; H=hist(z,n).astype(float); H/=H.sum()
U1,U2=np.meshgrid(np.arange(N),np.arange(N),indexing='ij')
def ordF(u1,u2):
    val=(d*u1*u1-u2*u2); o=np.full(val.shape,10**6,dtype=np.int64); nz=val!=0
    vv=np.abs(val[nz]); o[nz]=np.log2(vv&(-vv)).astype(np.int64); return o-2-od
lim=2*n-2-od-1; oq=ordF(U1,U2)
rho2=np.zeros((N,N)); qs=np.argwhere(H>0); w=H[H>0]
for (i,j) in np.argwhere((oq<lim)&((oq%2)==Dpar)):
    o=np.minimum(ordF((qs[:,0]-i)%N,(qs[:,1]-j)%N),lim); rho2[i,j]=(w*(2.0**(o+delta+1)-1)).sum()
rho2/=N**2
def toN(a):
    a=Fr(a); nn,dd=a.numerator,a.denominator; k=0
    while dd%2==0: dd//=2;k+=1
    M=N*2**8; val=(nn*pow(dd,-1,M))%M; t=val*N; assert t%(2**k)==0; return (t//2**k)%N
def F(rho,a,b): return (rho*np.exp(2j*np.pi*((U1*toN(a)+U2*toN(b))%N)/N)).sum()
def Phi0(a,b): return F(H*N*N/N**2*1.0,a,b)
def mob(a,b,r):
    c0=1+r*a; c1=r*b; den=c0*c0-d*c1*c1; return (a*c0-b*c1*d)/den,(b*c0-a*c1)/den,den
def chi_abs(nrm):
    x=Fr(nrm); nn,dd=x.numerator,x.denominator; k=0
    while nn%2==0: nn//=2;k+=1
    while dd%2==0: dd//=2;k-=1
    return (-1)**k*2.0**(-k)
def dp(x):
    dd=Fr(x).denominator;k=0
    while dd%2==0: dd//=2;k+=1
    return k
random.seed(2)
for _ in range(10):
    a=Fr(random.randrange(16),random.choice([2,4,8])); b=Fr(random.randrange(16),random.choice([1,2,4]))
    a2,b2,nj=mob(a,b,2)
    if max(dp(a2),dp(b2),dp(a),dp(b))>n-3: continue
    print(a,b,'->',a2,b2,' Phi0:',np.round(Phi0(a2,b2),5),np.round(chi_abs(nj)*Phi0(a,b),5),
          ' Phi2:',np.round(F(rho2,a2,b2),5),np.round(chi_abs(nj)*F(rho2,a,b),5))
print('rho2 at u=(f,y), f=1,5,7, y odd:',[round(rho2[f%N,y%N]*N*N,4) for f in (1,5,7) for y in (1,3,5,7)])
print('rho (density) at same u:',[round(H[f%N,y%N]*N*N,4) for f in (1,5,7) for y in (1,3,5,7)])
print('rho at y even:',[round(H[f%N,y%N]*N*N,4) for f in (1,5,7) for y in (0,2,4,6)])
