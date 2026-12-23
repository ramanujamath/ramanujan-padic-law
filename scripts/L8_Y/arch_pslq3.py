import mpmath as mp, sys
sys.path.insert(0,'.')
from arch_dual import *
from fractions import Fraction as Fr
name=sys.argv[1]; S=[int(a) for a in sys.argv[2].split(',')]; dil=[Fr(x) for x in sys.argv[3].split(',')] if len(sys.argv)>3 and sys.argv[3] else []
dps=int(sys.argv[4]) if len(sys.argv)>4 else 150
mp.mp.dps=dps+20
A,B,z=SER[name]
f0,d,kap=Yinf(A,B,z)
mp.mp.dps=dps
L=[mp.log(l) for l in S]
names=['fp','pi2']+[f'L{l}' for l in S]+[f'L{l}L{m}' for i,l in enumerate(S) for m in S[i:]]+[f'Li2({t})' for t in dil]
vals=[d,mp.pi**2]+L+[L[i]*L[j] for i in range(len(S)) for j in range(i,len(S))]+[mp.polylog(2,mp.mpf(t.numerator)/t.denominator) for t in dil]
r=mp.pslq(vals,maxcoeff=10**12,maxsteps=10**7)
print(name,' fp=',mp.nstr(d,30))
print({n:c for n,c in zip(names,r) if c} if r else None)
