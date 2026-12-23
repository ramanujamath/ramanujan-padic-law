"""(17,6,72), obs:f72Cclosed: closed forms among the one-block sums of thm:f72DLred, checked at 11<=p<hi:
 (a) s == (7/2)B_{p-3};  (b) x_p == -q^3/3 (third digit of the logarithmic congruence);  (c) y_p == (7/12)B - (27/2)q_p(2)^3;
 (d) b_KK - b_aK + b_aa == B/4 - (9/2)q_p(2)^3;  (e) 7b_KK + b_aK - 9b_aa == (49/4)B + (81/2)q_p(2)^3 + 30 q_p(2) H^(2)_{floor(p/3)};
 all mod p, q = q_p(8).  Found by an LLL search (rel_search) over 60 primes 17<=p<400 among b_KK, b_aK, b_aa, s, x_p, y_p, B,
 the cubic monomials in q_p(2), q_p(3) and q_p(2)H2, q_p(3)H2; these five span all relations found, and (C0), (C3), (C1'), (C2')
 lie in their span (checked symbolically below).  Usage: python3 closed_forms.py hi"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from conditions_fast import sums
from f72_DL_fast import primes
import sympy as sp
R = sp.Rational
cols = ['bKK', 'baK', 'baa', 's', 'x', 'y', 'B', 'q2c', 'H2q2']
def vec(d): return [R(d.get(c, 0)) for c in cols]
found = [vec({'s': 2, 'B': -7}), vec({'x': 1, 'q2c': 9}), vec({'y': 12, 'B': -7, 'q2c': 162}),
         vec({'bKK': 4, 'baK': -4, 'baa': 4, 'B': -1, 'q2c': 18}), vec({'bKK': 28, 'baK': 4, 'baa': -36, 'B': -49, 'q2c': -162, 'H2q2': -120})]
need = {'C0': vec({'bKK': 16, 'baK': -8, 's': -1, 'B': -11, 'H2q2': -30}), 'C3': vec({'bKK': 8, 'baK': -8, 'baa': 8, 's': -1, 'B': R(3, 2), 'q2c': 36}),
        "C1'": vec({'x': 1, 'y': 1, 'q2c': 27, 'H2q2': R(5, 2), 'B': R(1, 12), 'bKK': R(-1, 3), 'baK': R(-1, 3), 'baa': 1, 's': R(1, 12)}),
        "C2'": vec({'y': 2, 'q2c': 54, 'H2q2': R(15, 2), 'B': R(23, 24), 'bKK': 2, 'baK': -4, 'baa': 6})}
F = sp.Matrix(found)
print('rank of (a)-(e):', F.rank(), '; (C0),(C3),(C1\'),(C2\') in their span:', all(sp.Matrix(found + [v]).rank() == 5 for v in need.values()),
      '; span of the four + (b) = span of (a)-(e):', sp.Matrix(list(need.values()) + [found[1]]).rank() == 5)
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
bad = [0] * 5; n = 0
for p in primes(11, hi):
    s = sums(p); q = s['q']; P2 = p * p; P3 = p ** 3; n += 1
    i = lambda z: pow(z, -1, p)
    x = ((s['A0'] + q - p * q * q * pow(2, -1, P3)) % P3) // P2
    y = ((s['A2'] - s['A1'] - q * q * pow(2, -1, P2)) % P2) // p
    q2 = (pow(2, p - 1, P2) - 1) // p % p
    H2 = sum(pow(k * k, -1, p) for k in range(1, p // 3 + 1)) % p
    bKK, baK, baa, sg, B = [s[k] % p for k in ('BKK', 'BaK', 'Baa', 'sig', 'B')]
    tests = [(2 * sg - 7 * B), (x + q ** 3 * i(3)), (12 * y - 7 * B + 162 * q2 ** 3), (4 * (bKK - baK + baa) - B + 18 * q2 ** 3),
             (4 * (7 * bKK + baK - 9 * baa) - 49 * B - 162 * q2 ** 3 - 120 * q2 * H2)]
    for t in range(5):
        if tests[t] % p: bad[t] += 1
print('primes 11<=p<%d: %d; failures of (a)-(e): %s' % (hi, n, bad))
