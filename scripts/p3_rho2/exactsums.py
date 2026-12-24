"""Exact partial sums (levels k,l <= n) of the three local integrals:
Z(0,phi_2), Z'(0,phi_2)/log 2 (phi_2 = Char L_2, the incoherent section) and Z(0,psi) (psi = Char O_E in W^(2)),
and the Whittaker data at the trace-one classes u*.  Exact dyadic rationals."""
import numpy as np, sys, json
from fractions import Fraction as Fr
import lat, neigh, hist as H0
def I_exact(d):
    def I(k,m):
        if d==3:
            if k==0: return Fr(-1,2) if m>=0 else Fr(4)**m
            if m>-k: return Fr(4)**(-k)
            if m<-k: return Fr(4)**m
            return -Fr(2)**(-2*k+1)
        else:
            if k==0: return Fr(-1,2) if m>=0 else -Fr(2)**(2*m+1)
            if m>=-k: return Fr(4)**(-k)
            return -Fr(2)**(2*m+1)
    return I
def L_exact(d):
    od=lat.v2(d)
    def L(k,m):
        lxx=Fr(-(2+2*m+od),2)
        if k==0: oN=od+2*m
        else:
            o1=-2*k; o2=od+2*m; oN=min(o1,o2) if o1!=o2 else o1+1
        return lxx-max(0,-oN)
    return L
def zint_exact(Hc,tot,d,n,weight):
    I=I_exact(d)
    def box(k,l): return Fr(2)**(k+l)*Fr(int(Hc[::2**k, ::2**l].sum()),tot)
    s=Fr(0)
    for k in range(0,n+1):
        def Bk(l): return box(k,l)-(box(k-1,l) if k>0 else 0)
        # m >= 0: sum_m 2^{-m-1} I(k,m) w(k,m), I constant in m>=0 and w affine in m -> closed form
        A=I(k,0)*weight(k,0); B=I(k,1)*weight(k,1)-A   # w(k,m)=w0+m*dw for weight L; for weight 1, dw=0
        s+=Bk(0)*(A+B)   # sum 2^{-m-1}(A + m B) = A + B
        for l in range(1,n+1): s+=(Bk(l)-Bk(l-1))*I(k,-l)*weight(k,-l)
    return s
if __name__=='__main__':
    z=sys.argv[1]; n=int(sys.argv[2]); d={'-1/12':3,'1/100':6}[z]
    M1,M2,_=H0.forms(z); Ha=lat.hist(M1,M2,n); ta=int(Ha.sum())
    one=lambda k,m:1
    Z0=zint_exact(Ha,ta,d,n,one); Z1=zint_exact(Ha,ta,d,n,L_exact(d))
    A,B,_=neigh.forms(z); Hb=lat.hist(A,B,n); tb=int(Hb.sum())
    Zp=zint_exact(Hb,tb,d,n,one)
    out=dict(z=z,n=n,Z0_phi=str(Z0),Z1_phi=str(Z1),Z0_psi=str(Zp),
             Z1_minus_limit=str(Z1+Fr(1,2)),Zpsi_minus_limit=str(Zp+Fr(3,2)))
    print(json.dumps(out),flush=True)
