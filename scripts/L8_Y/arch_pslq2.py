import mpmath as mp, sys
sys.path.insert(0,'.')
from arch_deform import *
from fractions import Fraction as Fr
mp.mp.dps=70
h=mp.mpf(10)**-24
name=sys.argv[1]; S=[int(a) for a in sys.argv[2].split(',')]; dil=[Fr(x) for x in sys.argv[3].split(',')] if len(sys.argv)>3 and sys.argv[3] else []
A,B,z=SER[name]
f0,_=f(0,A,B,z); fp,kp=f(h,A,B,z); fm,km=f(-h,A,B,z); d=(fp-fm)/(2*h)
mp.mp.dps=42
L=[mp.log(l) for l in S]
names=['fp','pi2']+[f'L{l}' for l in S]+[f'L{l}L{m}' for i,l in enumerate(S) for m in S[i:]]+[f'Li2({t})' for t in dil]
vals=[d,mp.pi**2]+L+[L[i]*L[j] for i in range(len(S)) for j in range(i,len(S))]+[mp.polylog(2,mp.mpf(t.numerator)/t.denominator) for t in dil]
r=mp.pslq(vals,maxcoeff=10**7,maxsteps=10**7)
print(name,'f0=',mp.nstr(f0,30),' fp=',mp.nstr(d,30))
print({n:c for n,c in zip(names,r) if c} if r else None)
names=['f0']+[f'L{l}' for l in S]; vals=[f0]+L
r=mp.pslq(vals,maxcoeff=10**7,maxsteps=10**6); print('f0:',{n:c for n,c in zip(names,r) if c} if r else None)
