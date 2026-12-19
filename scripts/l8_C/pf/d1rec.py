import sys; sys.path.insert(0,'.')
from d1 import *
R=RHS_D1(); DF=DZ_D1().add(D(R),-1).simp()
for b,G in split(DF).items():
    DG=D(G)
    P=split(DG)
    print('node',b,'DG pieces',{bb:len(e.d) for bb,e in P.items()})
    for bb,e in P.items():
        for k,v in e.d.items(): print('   residual',bb,k,v)
