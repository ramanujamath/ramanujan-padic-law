import runpy, sys
from fractions import Fraction as Fr
M = runpy.run_path('eps_input.py', run_name='x')
e2=int(sys.argv[1])
bk = M['Book2']('-1/12', e2=e2, e3=2)
for sub in (False, True):
  for (m,b) in [(2,Fr(1,3)),(2,Fr(0)),(2,Fr(1,2)),(1,Fr(1,6)),(1,Fr(0)),(10,Fr(1,3)),(10,Fr(4,3))]:
    c=M['coeffs'](bk.loc[(2,sub)],Fr(m,2),b,12)
    print(sub,m,b,[str(x) for x in c], flush=True)
