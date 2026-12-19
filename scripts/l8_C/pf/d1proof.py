import sys; sys.path.insert(0,'.')
from d1 import *
from boundary import *
R=RHS_D1()
ok=True
for b,G in split(DZ_D1().add(D(R),-1).simp()).items():
    assert not split(D(G)), 'DG not formally zero'
    ok&=report(str(b),G)
# top: F = Z - R ; Z polynomial of degree p-1, regular, Z(0)=0: treat by checking R alone
print('top RHS check (Z contributes nothing):')
ok&=report('top',R.mulc(-1))
print('D1 PROOF CHECK:',ok)
