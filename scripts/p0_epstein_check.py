# Used in lem:p0epstein (sec/digits.tex): Epstein-type sums E_N(tau_u,s) for Leg32 (N=4) and Leg54 (N=3). Run: python3 scripts/p0_epstein_check.py
# Check E_N(tau_u,2) closed forms: E_4(i/2,s)=zeta(s)L(s,chi_-4)/((2^s+1)zeta(2s)),
# E_3(i/sqrt3,s)=1/2*3^(-s/2)*(2+4^(1-s))zeta(s)L(s,chi_-3)/((1+3^-s)zeta(2s)); and p0=(8pi^2/(3K))E.
from mpmath import mp, mpf, sqrt, pi, zeta, catalan, nsum, inf
from math import gcd
mp.dps=30
def E(N,w_im,s,R):
    # sum over coprime (c,d), N|c, up to sign: 1/2 * sum y^s/|c w + d|^(2s), w = i*w_im; truncated |c|,|d|<=R
    y=mpf(w_im); tot=mpf(0)
    for c in range(-R,R+1):
        if c%N: continue
        for d in range(-R,R+1):
            if (c,d)==(0,0) or gcd(c,d)!=1: continue
            tot+= (y/((c*y)**2+d**2))**s
    return tot/2
from mpmath import dirichlet
def Lchi(s,m):
    return dirichlet(s,{4:[0,1,0,-1],3:[0,1,-1]}[m])
s=2
L4=Lchi(2,4); L3=Lchi(2,3)
f4=zeta(s)*L4/((2**s+1)*zeta(2*s)); f3=mpf(1)/2*3**(-mpf(s)/2)*(2+4**(1-s))*zeta(s)*L3/((1+3**(-s))*zeta(2*s))
for R in (200,400):
    e4=E(4,mpf(1)/2,s,R); e3=E(3,1/sqrt(3),s,R)
    print(R,'E4',e4,'formula',f4,' E3',e3,'formula',f3)
print('p0 Leg32',8*pi**2/(3*16)*f4,' G/2',catalan/2)
print('p0 Leg54',8*pi**2/(3*27)*f3,' L3/2',L3/2)
# a second value of s as a check of the Dirichlet-series identities
s=3
f4=zeta(s)*Lchi(3,4)/((2**s+1)*zeta(2*s)); f3=mpf(1)/2*3**(-mpf(s)/2)*(2+4**(1-s))*zeta(s)*Lchi(3,3)/((1+3**(-s))*zeta(2*s))
print('s=3', E(4,mpf(1)/2,3,300), f4, E(3,1/sqrt(3),3,300), f3)
