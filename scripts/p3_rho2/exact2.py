"""Exact values of the open-orbit integrals of prop:P3rhoorbit for any of the seven series:
Z = Z_n + T_n, with Z_n the exact sum over the boxes k,l <= n (histogram of q mod 2^n) and T_n the closed-form tail,
valid once the Gauss sum equals C0 chi(x) |x|_F^{-1} outside the boxes (checked here on the grid; proved in the paper
from the invariance of the section under n^-(beta), beta in a power of the prime).
Usage: python3 exact2.py z n   -> json with Z(0,phi), Z'(0,phi)/log2, Z(0,psi), C0's, kappa data, rho2."""
import sys, json, numpy as np, sympy as sp
from fractions import Fraction as Fr
import ser, lat
def F(x): return sp.Rational(x.numerator,x.denominator) if isinstance(x,Fr) else sp.Rational(x)
def shellI(od,k,m):
    if od==0:
        if k==0: return sp.Rational(-1,2) if m>=0 else sp.Integer(4)**m
        if m>-k: return sp.Integer(4)**(-k)
        if m<-k: return sp.Integer(4)**m
        return -sp.Integer(2)**(1-2*k)
    else:
        if k==0: return sp.Rational(-1,2) if m>=0 else -sp.Integer(2)**(2*m+1)
        if m>=-k: return sp.Integer(4)**(-k)
        return -sp.Integer(2)**(2*m+1)
def oN(od,k,m):
    if k==0: return od+2*m
    o1=-2*k; o2=od+2*m
    return min(o1,o2) if o1!=o2 else o1+1
def Lw(od,k,m): return sp.Rational(-(2+2*m+od),2)-max(0,-oN(od,k,m))
def partial(Hc,tot,od,n,deriv):
    def box(k,l): return sp.Integer(2)**(k+l)*sp.Rational(int(Hc[::2**k, ::2**l].sum()),tot)
    s=sp.Integer(0)
    for k in range(n+1):
        Bk=lambda l: box(k,l)-(box(k-1,l) if k>0 else 0)
        A=shellI(od,k,0)*(Lw(od,k,0) if deriv else 1); B=(shellI(od,k,1)*(Lw(od,k,1) if deriv else 1))-A
        s+=Bk(0)*(A+B)
        for l in range(1,n+1): s+=(Bk(l)-Bk(l-1))*shellI(od,k,-l)*(Lw(od,k,-l) if deriv else 1)
    return s
def _geo(x,M,i):
    """sum_{m>=M} x^m m^i, |x|<1, i in {0,1,2}; M may be symbolic"""
    if i==0: return x**M/(1-x)
    if i==1: return x**M*(M*(1-x)+x)/(1-x)**2
    if i==2: return x**M*(M**2*(1-x)**2+2*M*x*(1-x)+x*(1+x))/(1-x)**3
def gsum(terms,var,lo=None,hi=None):
    """terms: list of (coef, a, i) meaning coef * 2^(a*var) * var^i (coef free of var);
    sum over var>=lo (lo finite) or var<=hi (hi finite). Returns sympy expression."""
    out=0
    for c,a,i in terms:
        if lo is not None:
            x=sp.Integer(2)**a; assert a<0
            out+=c*_geo(x,lo,i)
        else:   # var = -j, j >= -hi
            x=sp.Integer(2)**(-a); assert a>0
            out+=c*(-1)**i*_geo(x,-hi,i)
    return out
def tail(od,n,deriv):
    """sum over shells outside the boxes of vol * chi(x)|x|_F^{-1} * I * (L if deriv), C0 = 1, exact.
    Each piece: kvol * 2^(-m-1) * sign * 2^oN * I(k,m) * (L), all of the form c 2^(a m) m^i."""
    K=sp.Symbol('K',integer=True,positive=True); m=sp.Symbol('m',integer=True)
    def piece(kvol_exp,kvol_c,oN_m,oN_c,sign,I_m,I_c,Ic_coef):
        # value = kvol_c 2^kvol_exp * 2^(-m-1) * sign * 2^(oN_m m + oN_c) * Ic_coef*2^(I_m m + I_c) * (L)
        # L = -(2+od)/2 - m + oN_m m + oN_c
        c0=kvol_c*sp.Integer(2)**(kvol_exp-1+oN_c+I_c)*sign*Ic_coef
        a=-1+oN_m+I_m
        if not deriv: return [(c0,a,0)]
        Lc=sp.Rational(-(2+od),2)+oN_c; Lm=-1+oN_m
        return [(c0*Lc,a,0),(c0*Lm,a,1)]
    tot=sp.Integer(0)
    for kk in range(0,n+1):   # m <= -n-1 ; oN = od + 2m ; I = 4^m (od=0) or -2^(2m+1) (od=1)
        kc=1 if kk==0 else sp.Integer(2)**(kk-1)
        if od==0: t=piece(0,kc,2,0,1,2,0,1)
        else: t=piece(0,kc,2,1,-1,2,1,-1)
        tot+=gsum(t,m,hi=-n-1)
    # k = K > n, all m
    kc=sp.Integer(2)**(K-1)
    if od==0:
        inner=gsum(piece(0,kc,0,-2*K,1,0,-2*K,1),m,lo=-K+1)+gsum(piece(0,kc,2,0,1,2,0,1),m,hi=-K-1)
        mm=-K; v=kc*sp.Integer(2)**(-mm-1)*(-1)*sp.Integer(2)**(-2*K+1)*(-sp.Integer(2)**(1-2*K))
        if deriv: v*=(sp.Rational(-2,2)-mm+(-2*K+1))
        inner+=v
    else:
        inner=gsum(piece(0,kc,0,-2*K,1,0,-2*K,1),m,lo=-K)+gsum(piece(0,kc,2,1,-1,2,1,-1),m,hi=-K-1)
    inner=sp.expand(sp.simplify(inner))
    # inner is a sum of c * 2^(a K) * K^i : collect
    tot+=sp.summation(inner,(K,n+1,sp.oo))
    return sp.nsimplify(sp.simplify(tot))
def gauss_check(Hc,tot,d,od,n,C0=None):
    """G(x) = sum_u H(u) e(a u1 + b u2) on the grid x = (i + j sqrt d)/2^n; compare with C0 chi(x)|x|_F^{-1} for |x|_F >= R"""
    N=2**n; G=np.fft.ifft2(Hc.astype(float)/tot)*N*N
    rows=[]
    for i in range(N):
        for j in range(N):
            a=Fr(i,N); b=Fr(j,N)
            if a==0 and b==0: continue
            o=ser.v2(a*a-d*b*b)
            rows.append((o,i,j,G[i,j]))
    # C0 from the most negative oN
    best={}
    for o,i,j,g in rows:
        best.setdefault(o,[]).append(g*(-1)**o*2.0**(-o))
    return {o:(np.round(np.mean(v).real,8),np.round(np.max(np.abs(np.array(v)-np.mean(v))),8)) for o,v in sorted(best.items())}
if __name__=='__main__':
    z=sys.argv[1]; n=int(sys.argv[2]); D=ser.data(z); d,od=D['d'],D['od']
    Ha=lat.hist(D['M1'],D['M2'],n); ta=int(Ha.sum())
    A,B=ser.neighbour(D); Hb=lat.hist(A,B,n); tb=int(Hb.sum())
    ga=gauss_check(Ha,ta,d,od,n); gb=gauss_check(Hb,tb,d,od,n)
    print('phi: C0 by ord_2 N(x) (mean, spread):',ga)
    print('psi: C0 by ord_2 N(x) (mean, spread):',gb)
def C0_of(g,threshold):
    vals={round(v[0],6) for o,v in g.items() if o<=threshold}
    spreads=[v[1] for o,v in g.items() if o<=threshold]
    assert len(vals)==1 and max(spreads)<1e-9, (vals,spreads)
    return sp.nsimplify(vals.pop())
def run(z,n,thr):
    D=ser.data(z); d,od=D['d'],D['od']
    Ha=lat.hist(D['M1'],D['M2'],n); ta=int(Ha.sum())
    A,B=ser.neighbour(D); Hb=lat.hist(A,B,n); tb=int(Hb.sum())
    Ca=C0_of(gauss_check(Ha,ta,d,od,n),thr); Cb=C0_of(gauss_check(Hb,tb,d,od,n),thr)
    T0=tail(od,n,False); T1=tail(od,n,True)
    Z0=partial(Ha,ta,od,n,False)+Ca*T0
    Z1=partial(Ha,ta,od,n,True)+Ca*T1
    Zp=partial(Hb,tb,od,n,False)+Cb*T0
    return dict(z=z,n=n,C0_phi=str(Ca),C0_psi=str(Cb),Z0_phi=str(sp.nsimplify(Z0)),Z1_phi=str(sp.nsimplify(Z1)),Z0_psi=str(sp.nsimplify(Zp)))
if __name__=='__main__' and len(sys.argv)>3:
    print(json.dumps(run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))),flush=True)
