import sys; sys.path.insert(0,'.')
from d1 import *
from pnum import numeval
R=RHS_D1(); DF=DZ_D1().add(D(R),-1).simp()
print('DF',numeval(DF,43))
for b,e in split(DF).items(): print(b,numeval(e,43),numeval(e,47))
