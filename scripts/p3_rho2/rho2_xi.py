"""rho_2 for every quadratic torus character theta = xi o N (xi a quadratic character of Q_2^x mod chi_F),
by direct summation over x = a + b sqrt(d) in F_2 (a in 2^-n Z/Z, b = 2^m beta).
Integrand: (mu xi)(b) |2b sqrt d|^s max(1,|x|_F)^{-s} Phi_0(a,b) I^xi(a,b),
I^xi(a,b) = int_{Z_2} xi(N(t-x)) |N(t-x)|^{-1} dt.  xi = mu (unramified) reproduces rho2.py."""
import numpy as np, sys, functools
from fractions import Fraction as Fr
from hist import hist
def v2(x):
    x=int(x)
    if x==0: return 10**9
    k=0
    while x%2==0: x//=2; k+=1
    return k
# quadratic characters of Q_2^x: xi(2^k u) = s2^k * eps(u), eps on (Z/8)^x
def make_xi(name):
    tab={'1':(1,{1:1,3:1,5:1,7:1}),'mu':(-1,{1:1,3:1,5:1,7:1}),
         'chi-1':(1,{1:1,3:-1,5:1,7:-1}),'chi2':(1,{1:1,3:-1,5:-1,7:1}),'chi-2':(1,{1:1,3:1,5:-1,7:-1})}
    base=name.replace('mu*','') if name.startswith('mu*') else name
    s2,eps=tab[base]
    if name.startswith('mu*'): s2=-s2
    return (s2,tuple(sorted(eps.items())))
def xi_val(xi,num,den):  # xi(num/den), num,den ints, nonzero
    s2,eps=xi; eps=dict(eps); k=v2(num)-v2(den); u=(num>>v2(num))*(den>>v2(den))  # parity class: num_odd*den_odd ~ num_odd/den_odd mod squares
    return (s2**(k%2))*eps[u%8]
@functools.lru_cache(maxsize=None)
def ball_int(xi,c_num,c_den,r,Cn,Cd):
    """int_{u in c + 2^r Z_2} xi(u^2-C)/|u^2-C| du, c=c_num/c_den, C=Cn/Cd (c_den, Cd powers of 2 times odd ok)"""
    c=Fr(c_num,c_den); C=Fr(Cn,Cd)
    D0=c*c-C
    o=v2(D0.numerator)-v2(D0.denominator)
    oc=v2(c.numerator)-v2(c.denominator) if c!=0 else 10**9
    if D0!=0 and o+3<=min(r+1+oc,2*r):
        val=xi_val(xi,D0.numerator,D0.denominator)*Fr(2)**o
        return val*Fr(1,1)*(Fr(2)**(-r))
    if r>60: return Fr(0)
    s=Fr(2)**r
    return ball_int(xi,(c).numerator,(c).denominator,r+1,Cn,Cd)+ball_int(xi,(c+s).numerator,(c+s).denominator,r+1,Cn,Cd)
def Ixi(xi,a,b):
    C=3*b*b if D==3 else 6*b*b
    C=Fr(C)
    # u = t - a over t in Z_2 : ball centred -a radius 2^0
    c=-Fr(a)
    return ball_int(xi,c.numerator,c.denominator,0,C.numerator,C.denominator)
def run(z,n,xiname,M=24):
    global D
    D={'-1/12':3,'1/100':6}[z]; od=v2(D); delta=2 if D==3 else 3; Dpar={'-1/12':1,'1/100':0}[z]
    xi=make_xi(xiname); mu=make_xi('mu')
    N=2**n; H=hist(z,n).astype(float); H/=H.sum()
    U1,U2=np.meshgrid(np.arange(N),np.arange(N),indexing='ij')
    def ordF(u1,u2):
        val=(D*u1*u1-u2*u2); o=np.full(val.shape,10**6,dtype=np.int64); nz=val!=0
        vv=np.abs(val[nz]); o[nz]=np.log2(vv&(-vv)).astype(np.int64); return o-2-od
    lim=2*n-2-od-1; oq=ordF(U1,U2)
    rho2=np.zeros((N,N)); qs=np.argwhere(H>0); w=H[H>0]
    for (i,j) in np.argwhere((oq<lim)&((oq%2)==Dpar)):
        o=np.minimum(ordF((qs[:,0]-i)%N,(qs[:,1]-j)%N),lim); rho2[i,j]=(w*(2.0**(o+delta+1)-1)).sum()
    rho2/=N**2
    P0=np.fft.ifft2(H)*N*N; P2=np.fft.ifft2(rho2)*N*N   # Phi(a=i/N,b=j/N) = sum_u rho(u) e(+(i u1+j u2)/N)
    Z0=Z1=Z2=0.0
    nb=n+3; units=[bb for bb in range(1,2**nb,2)]; wb=Fr(1,2**nb)
    for i in range(N):
        a=Fr(i,N); k=max(0,-(v2(i)-n)) if i else 0
        for m in range(-n,M+1):
            for beta in units:
                b=Fr(2)**m*beta
                bm=(b-int(b)) if True else 0
                bmod=Fr(b.numerator%b.denominator,b.denominator) if b.denominator>1 else Fr(0)
                j=int(bmod*N)%N
                ph=xi_val(mu,b.numerator,b.denominator)*xi_val(xi,b.numerator,b.denominator)
                I=Ixi(xi,a,b)
                if I==0: continue
                Nx=a*a-D*b*b; oN=v2(Nx.numerator)-v2(Nx.denominator)
                L=-(2+2*m+od)/2-max(0,-oN)
                wgt=float(wb*Fr(2)**(-m))*ph*float(I)
                Z0+=wgt*P0[i,j].real; Z1+=wgt*L*P0[i,j].real; Z2+=wgt*P2[i,j].real
    print(f'z={z} n={n} xi={xiname}: Z(0)={Z0:.6g} Z\'(0)/log2={Z1:.6g} Z(0,Phi2)={Z2:.6g} ratio={Z1/Z2 if abs(Z2)>1e-12 else float("nan"):.6g}',flush=True)
if __name__=='__main__':
    run(sys.argv[1],int(sys.argv[2]),sys.argv[3],int(sys.argv[4]) if len(sys.argv)>4 else 16)
