# Which single finite dilogarithm carries Phi_5 (modulo the 2,3-part)?
from common import *
from fit import fit, show
pr = list(primerange(13, 200))
cands = [Fr(80, 81), Fr(1, 81), Fr(-1, 80), Fr(81, 80), Fr(16, 81), Fr(5, 9), Fr(4, 5), Fr(5, 4), Fr(-1, 4), Fr(1, 4), Fr(-4), Fr(6), Fr(1, 6),
         Fr(5, 6), Fr(1, 16), Fr(-5, 4), Fr(5, 81), Fr(25, 81), Fr(1, 80), Fr(-1, 81), Fr(10, 9), Fr(1, 10), Fr(9, 10), Fr(-1, 9), Fr(1, 25),
         Fr(-1, 24), Fr(24, 25), Fr(1, 5), Fr(-1, 5), Fr(5), Fr(-5), Fr(-1, 15), Fr(16, 15), Fr(4, 9), Fr(-80), Fr(-1, 8640), Fr(1, 8748), Fr(-1, 540), Fr(4, 125)]
nm = ['Phi5', 'Li(t)', 'q2^2', 'q3^2', 'q2q3', 'Li(-2)']
for t in cands:
    rows = {}
    for p in pr:
        q2, q3, q5 = q(2, p), q(3, p), q(5, p)
        phi = (25*q5*q5-120*q2*q5-240*q3*q5+30*Li2(Fr(1, 5), p)+20*Li2(Fr(-1, 5), p)) % p
        rows[p] = [phi, Li2(t, p), q2*q2 % p, q3*q3 % p, q2*q3 % p, Li2(-2, p)]
    b = fit(rows, pr, nm)
    if b and b[1]: print(t, show(b, nm))
print('done')
