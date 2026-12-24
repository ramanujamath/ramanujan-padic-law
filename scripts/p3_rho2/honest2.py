import numpy as np, sys
from fractions import Fraction as Fr
import lat, neigh, covtest
z=sys.argv[1]; n=int(sys.argv[2]); d={'-1/12':3,'1/100':6}[z]
PIv={3:(1,1),6:(0,1)}[d]
# pi*O_E : basis pi*(1,s,w,sw) ; pi = p0 + p1 s
p0,p1=PIv
piOE=[[p0,p1,0,0],[d*p1,p0,0,0],[0,0,p0,p1],[0,0,d*p1,p0]]
cands=[('O_E',None),('O_F[sqrt-3]',[[1,0,0,0],[0,1,0,0],[1,0,2,0],[0,1,0,2]]),('pi O_E',piOE),
       ('O_F+pi O_E',[[1,0,0,0],[0,1,0,0],[0,0,p0,p1],[0,0,d*p1,p0]])]
for name,basis in cands:
    A,B,_=neigh.forms(z,basis=basis)
    integ=all(Fr(x).denominator==1 for r in A+B for x in r)
    cov=covtest.run(A,B,d,e=5) if integ else None
    if not integ: print(name,'non-integral'); continue
    Hb=lat.hist(A,B,n).astype(float); Hb/=Hb.sum()
    print(f'{name}: K0(2)-covariance mismatches {cov}, Z(0,psi)={lat.zint(Hb,d,n):.6g}')
