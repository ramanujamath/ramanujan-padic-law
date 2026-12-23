import sys, runpy, json
from fractions import Fraction as Fr
M = runpy.run_path('eps_input.py', run_name='x')
z = sys.argv[1]; bk = M['Book2'](z)
for n in [int(a) for a in sys.argv[2:]]:
    row = {}
    for Q in (1, 2, 3, 6):
        s = bk.S(n*Q, Q % 2 == 0, Q % 3 == 0)
        row[Q] = {int(l): str(Fr(1, Q)*v) for l, v in s.items()}
    print(json.dumps({'n': n, 'perW(1/Q)S': row}), flush=True)
