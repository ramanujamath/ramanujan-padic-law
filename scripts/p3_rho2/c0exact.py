"""Exact C0 for the far-out Gauss sum Phi_0(x) = C0 chi(x)|x|_F^{-1}: evaluate Phi_0 exactly (sympy, roots of unity) at
x = 1/8 and x = sqrt(d)/8 from the histogram of q = (q1,q2) mod 8 (vol(Lambda) = 1)."""
import sys, sympy as sp, numpy as np
import ser, lat
def phi0(H,i,j,N):
    tot=int(H.sum()); z=sp.exp(2*sp.pi*sp.I/N); s=0
    for (u1,u2) in np.argwhere(H>0): s+=int(H[u1,u2])*z**((int(u1)*i+int(u2)*j)%N)
    return sp.nsimplify(sp.simplify(sp.expand_complex(s/tot)))
for z in sys.argv[1:]:
    D=ser.data(z); d,od=D['d'],D['od']; n=3; N=8
    out=[]
    for name,(M1,M2) in (('phi',(D['M1'],D['M2'])),('psi',ser.neighbour(D))):
        H=lat.hist(M1,M2,n)
        for (i,j) in ((1,0),(0,1)):
            a=sp.Rational(i,N); b=sp.Rational(j,N); o=ser.v2(sp.Rational(a*a-d*b*b).p)-ser.v2(sp.Rational(a*a-d*b*b).q)
            val=phi0(H,i,j,N); out.append((name,(i,j),o,val,sp.nsimplify(val*(-1)**o*sp.Integer(2)**(-o))))
    print(z,out,flush=True)
