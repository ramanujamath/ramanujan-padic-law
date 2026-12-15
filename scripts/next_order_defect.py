"""Check the next-order defect formulas in degrees p..2p-1 against the exact Frobenius matrix."""
import sys; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import h1_frobenius as H, h1_frobenius_az as Z
from fractions import Fraction as Fr
from sympy import bernoulli
def md(x,M): x=Fr(x); return x.numerator*pow(x.denominator,-1,M)%M
def azcheck(abcd,p):
    a,b,c,d=abcd; M=2*p
    Phi,G,F=Z.frob_az(abcd,p,M)
    u=[F[0][n] for n in range(M)]     # u_n = r_n(0)
    st=[Fr(0),Fr(1)]
    for n in range(2,p):
        st.append(((2*n-1)*(a*(n-1)**2+a*(n-1)+b)*st[n-1]-(n-1)*(c*(n-1)**2+d)*st[n-2])/Fr(n**3))
    P4=p**4; bad=0
    gam=(u[p]-u[1])
    for k in range(p):
        lhs=md(Phi[0][0][p+k]-G[0][p+k],P4)
        if d==0:
            rhs=md(gam*u[k]-c*p**3*u[p-1]*st[k]+b*p**3*F[3][k],P4)
        else:
            rhs=md(-p*d*u[p-1]*st[k],p**2)
            lhs%=p**2
        bad+= lhs!=rhs
    return bad, H.vp(gam,p), md(u[p-1],p)
def cfam(abc,p):
    a,b,c=abc; M=2*p
    Phi,G,F=H.frob(a,b,c,p,M)
    v=[F[0][n] for n in range(M)]
    # psi_k(w) for the shifted recurrence: sigma_k(w) = w psi_k(w); expand psi to first order in w
    K=2
    def mul(P,Q): return [P[0]*Q[0], P[0]*Q[1]+P[1]*Q[0]]
    def inv(P): return [1/P[0], -P[1]/P[0]**2]
    def lin(n0): return [Fr(n0),Fr(1)]
    # sigma_{-1}=1, sigma_0=0, sigma_1 = -4c w(4w^2-1)/(1+w)^3  -> psi_1 = -4c(4w^2-1)/(1+w)^3
    psi=[None,[Fr(0),Fr(0)]]  # index shift: psi[k+1]
    w1=lin(1); cube=mul(mul(w1,w1),w1)
    psi.append(mul([Fr(4*c),Fr(0)],inv(cube)))   # (4w^2-1) -> -1 + O(w^2):  -4c(-1)=4c
    for k in range(2,p):
        n=lin(k); m=lin(k-1)
        q=mul(m,m); q=[a*q[0]+a*m[0]+b, a*q[1]+a*m[1]]
        t1=mul([Fr(2*(2*k-1)),Fr(4)],q)
        s2=mul(m,m); s2=[4*s2[0]-1,4*s2[1]]
        t2=mul([Fr(4*c),Fr(0)],mul(m,s2))
        rhs=[mul(t1,psi[k])[i]-mul(t2,psi[k-1])[i] for i in range(2)]
        psi.append(mul(rhs,inv(mul(mul(n,n),n))))
    sQ=[psi[k+1][0]/(4*c) for k in range(p)]; s1=[psi[k+1][1]/(4*c) for k in range(p)]
    delta=(F[0][p]/Fr(2*p*p-0) if False else None)
    u_p=Fr(v[p])/2/ (1)  # placeholder
    from math import comb
    up=v[p]/comb(2*p,p); upm=v[p-1]/comb(2*p-2,p-1)
    dl=(up-b)/p**2
    Bp=Fr(bernoulli(p-3))
    P4=p**4; bad=0
    for k in range(p):
        lhs=md(Phi[0][0][p+k]-G[0][p+k],P4)
        rhs=p*p*(2*dl*v[k]-4*c*upm*sQ[k])+p**3*(2*dl*F[1][k]-4*c*upm*(s1[k]+2*sQ[k])-Fr(4,3)*b*Bp*v[k]+2*b*F[3][k])
        bad+= lhs!=md(rhs,P4)
    return bad
for p in (7,11,13):
    for name,abcd in [('Apery',(17,5,1,0)),('Domb',(10,4,64,0)),('AZ(12,4,16,0)',(12,4,16,0)),('AZ(14,6,192,-12)',(14,6,192,-12))]:
        print(p,name,'mismatches',azcheck(abcd,p))
    for name,abc in [('6A',(7,2,-8)),('(10,3,9)',(10,3,9)),('L8',(12,4,32)),('L5',(11,3,-1))]:
        print(p,name,'mismatches',cfam(abc,p))
