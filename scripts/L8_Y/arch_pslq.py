import mpmath as mp, sys
sys.path.insert(0,'.')
from arch_deform import *
mp.mp.dps=60
h=mp.mpf(10)**-20
A,B,z=SER['1/64']
fp,kp=f(h,A,B,z); fm,km=f(-h,A,B,z); d=(fp-fm)/(2*h); dk=(kp-km)/(2*h)
mp.mp.dps=36
G=mp.catalan; L2=mp.log(2); pi=mp.pi; z3=mp.zeta(3)
names=['k1','1','G','pi','pilog2','Glog2','pi2','log2','log2sq','z3','pi3','G/pi','z3/pi','Imli3']
vals=[dk,1,G,pi,pi*L2,G*L2,pi**2,L2,L2**2,z3,pi**3,G/pi,z3/pi,mp.im(mp.polylog(3,(1+1j)/2))]
print('kappa\'', mp.pslq(vals,maxcoeff=10**5,maxsteps=10**6))
vals[0]=d; print('fprime', mp.pslq(vals,maxcoeff=10**5,maxsteps=10**6))
