import sys
from fractions import Fraction as Fr
from fit_yhat import q, Li2, Lval
from yhat_explicit import explicit
from yhat_modp import SER, md
REL = {'Yhat': -63, 'chiL': 285273, 'q2q2': -163680, 'q2q3': 108570, 'q2q5': 20900, 'q2q11': 60500, 'q3q3': -18810, 'q3q5': -39600, 'q5q5': -4400, 'q5q11': 24200, 'q11q11': -24200, 'Li2(-1/2)': -12100, 'Li2(-2)': 24200, 'Li2(-2/3)': 6702, 'Li2(-3/2)': -10052, 'Li2(-1/4)': 29040, 'Li2(-5/6)': 16230, 'Li2(-6/5)': -19475, 'Li2(-3/8)': -52800, 'Li2(-2/9)': -29700}
lo, hi = int(sys.argv[1]), int(sys.argv[2])
ser = SER[4]; ok = n = 0
for p in range(lo, hi):
    if any(p % d == 0 for d in range(2, int(p**.5)+1)) or p in (2, 3, 5, 7, 11, 1427): continue
    T1, Y = explicit(ser, p); L, chi = Lval(p, -3)
    val = 0
    for k, c in REL.items():
        if k == 'Yhat': x = Y
        elif k == 'chiL': x = chi*L
        elif k.startswith('Li2'): x = Li2(Fr(k[4:-1]), p)
        else:
            a, b = k[1:].split('q'); x = q(int(a), p)*q(int(b), p)
        val += c*x
    n += 1; ok += val % p == 0
print(ok, '/', n, 'primes in', lo, hi)
