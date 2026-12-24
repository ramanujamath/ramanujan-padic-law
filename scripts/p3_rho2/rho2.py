"""rho_2 of prop:P3Clocal by the open-orbit integral at 2.
Z(s) = C int_F |x-xbar|^s max(1,|x|_F)^{-s} Phi_0(x) I(x) dx,  Phi_0(x) = int_L psi(tr(x Q_alpha(v))) dv,
I(x) = int_{Z_2} chi_{E/F}(t-x) |N(t-x)|^{-1} dt  (f = 1_{Z_2}, the Iwahori vector of the Steinberg factor).
All box integrals of Phi_0 (resp. of the neighbour section) are lattice counts from the histogram of (q1,q2)."""
import numpy as np, sys, math
from fractions import Fraction as Fr
from hist import hist
def v2(x):
    x=int(x)
    if x==0: return 10**6
    k=0
    while x%2==0: x//=2; k+=1
    return k
def run(z,n,verbose=True):
    d={'-1/12':3,'1/100':6}[z]; od=v2(d); delta=v2(12 if d==3 else 24)
    Dpar={'-1/12':1,'1/100':0}[z]           # D = {ord_F lambda == Dpar mod 2}
    N=2**n; H=hist(z,n).astype(np.float64); H/=H.sum()
    U1,U2=np.meshgrid(np.arange(N),np.arange(N),indexing='ij')
    # ord_F lambda(u) = ord_2(d u1^2 - u2^2) - 2 - od ; known if < 2n - 2 - od - margin
    def ordF(u1,u2):
        val=(d*u1*u1-u2*u2)
        o=np.full(val.shape,10**6,dtype=np.int64); nz=val!=0
        vv=np.abs(val[nz]); low=vv&(-vv); o[nz]=np.log2(low).astype(np.int64)
        return o-2-od
    lim=2*n-2-od-1                           # ord_F reliable below this
    oq=ordF(U1,U2)
    massD=H[(oq<lim)&((oq%2)==Dpar)].sum()
    if verbose: print('mass of q(L) on D (should be 0):',massD)
    # Box(k,l) for Phi_0
    def box(Hh,k,l): return 2.0**(k+l)*Hh[::2**k, ::2**l].sum()
    # rho2 density on grid: for u in D: sum_q H[q] (2^{o(q-u)+delta+1}-1)
    rho2=np.zeros((N,N))
    qs=np.argwhere(H>0); w=H[H>0]
    for (i,j) in np.argwhere((oq<lim)&((oq%2)==Dpar)):
        o=ordF((qs[:,0]-i)%N,(qs[:,1]-j)%N); o=np.minimum(o,lim)
        rho2[i,j]=(w*(2.0**(o+delta+1)-1)).sum()
    # u near 0 (unreliable ord): leave 0 (truncation)
    H2=rho2/N**2   # integral of density over grid cell
    def I(k,m):
        if d==3:
            if k==0: return -0.5 if m>=0 else 4.0**m
            if m>-k: return 4.0**-k
            if m<-k: return 4.0**m
            return -2.0**(-2*k+1)
        else:
            if k==0: return -0.5 if m>=0 else -2.0**(2*m+1)
            if m>=-k: return 4.0**-k
            return -2.0**(2*m+1)
    def L(k,m):
        lxx=-(2+2*m+od)/2
        if k==0: oN=od+2*m
        else:
            o1=-2*k; o2=od+2*m
            oN=min(o1,o2) if o1!=o2 else o1+1
        return lxx-max(0,-oN)
    def total(Hh,weight):
        tot=0.0
        for k in range(0,n+1):
            def Bk(l): return box(Hh,k,l)-(box(Hh,k-1,l) if k>0 else 0.0)
            # m>=0 : sum_m 2^{-m-1} I L  with Bk(0)
            s=0.0
            for m in range(0,80): s+=2.0**(-m-1)*I(k,m)*weight(k,m)
            tot+=Bk(0)*s
            for l in range(1,n+1):
                tot+=(Bk(l)-Bk(l-1))*I(k,-l)*weight(k,-l)
        return tot
    Z0=total(H,lambda k,m:1.0)
    Z1=total(H,L)                 # Z'(0)/log 2
    Z2=total(H2,lambda k,m:1.0)   # Z(0, Phi^(2))
    if verbose: print(f'z={z} n={n}: Z(0)={Z0:.6g}  Z\'(0)/log2={Z1:.6g}  Z(0,Phi2)={Z2:.6g}  rho2={Z1/Z2:.6g}')
    return Z0,Z1,Z2
if __name__=='__main__':
    run(sys.argv[1],int(sys.argv[2]))
