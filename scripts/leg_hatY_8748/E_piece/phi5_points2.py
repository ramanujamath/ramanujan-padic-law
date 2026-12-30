from common import *
from fit import fit, show
from phi5_points import cands
pr = list(primerange(13, 200))
nm = ['Li(t)', 'Li(1/5)', 'Li(-1/5)', 'q2^2', 'q3^2', 'q5^2', 'q2q3', 'q2q5', 'q3q5', 'Li(-2)']
for t in cands+[Fr(2, 5), Fr(3, 5), Fr(-2, 5), Fr(-3, 5), Fr(8, 5), Fr(-4, 5), Fr(9, 5), Fr(1, 15), Fr(3, 2)*0+Fr(15, 16), Fr(25, 24), Fr(-1, 4)]:
    rows = {p: [Li2(t, p)]+basis(p, nm[1:]) for p in pr}
    b = fit(rows, pr, nm); print(t, show(b, nm))
