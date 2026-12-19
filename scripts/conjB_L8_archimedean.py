"""obs:L8arch, rem:L8lit in sec/digits.tex (2026-12-19). L8, C-family (12,4,32), z=1/64.
Checks (mpmath, 50+ digits): sum (6n+1) v_n/64^n = 8/pi; sum (6n+1) s_n/64^n = 2G/pi - log(2)/2;
PSLQ finds no relation with coefficients <= 1000 for Y_inf = 6 sum s_n/64^n + sum (6n+1) s'_n/64^n in the basis of obs:L8arch.
Usage: python3 conjB_L8_archimedean.py"""
import sys, os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from conjB_L8_derivative_closedform import varsigma
mp.mp.dps=60
N=200; vs=varsigma(N); s=[x[1]/128 for x in vs]; sd=[x[2]/128 for x in vs]
a,b,c=12,4,32; v=[mp.mpf(1),mp.mpf(8)]
for n in range(2,N):
    v.append((2*(2*n-1)*(a*(n-1)**2+a*(n-1)+b)*v[-1]-4*c*(n-1)*(2*n-3)*(2*n-1)*v[-2])/mp.mpf(n)**3)
fl=lambda q: mp.mpf(q.numerator)/q.denominator; z=mp.mpf(1)/64; G=mp.catalan; L2=mp.log(2); pi=mp.pi
Sv=mp.fsum((1+6*n)*v[n]*z**n for n in range(N)); T1=mp.fsum((1+6*n)*fl(s[n])*z**n for n in range(N))
print('sum (6n+1)v_n/64^n - 8/pi =', mp.nstr(Sv-8/pi,5))
print('sum (6n+1)s_n/64^n - (2G/pi - log2/2) =', mp.nstr(T1-(2*G/pi-L2/2),5))
Y=6*mp.fsum(fl(s[n])*z**n for n in range(N))+mp.fsum((1+6*n)*fl(sd[n])*z**n for n in range(N))
ImLi3=mp.im(mp.polylog(3,(1+1j)/2))
basis=[Y,1,L2,L2**2,pi,pi**2,pi*L2,G,G/pi,G*L2/pi,G**2/pi**2,L2/pi,1/pi,ImLi3/pi]
print('Y_inf =',mp.nstr(Y,30),'; PSLQ (coeff<=1000):',mp.pslq(basis,maxcoeff=1000,maxsteps=10**6))
