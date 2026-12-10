"""Mod p^4 law for the 11 rational Ramanujan series for 1/pi in the level-1 family (1/2)(1/6)(5/6):
   S(p) = sum_{n<p} (A n + B) (6n)!/((3n)! n!^3) j^{-n}  ==  B chi(p) p + c p^3 L(3-p, chi)   (mod p^4),
where j = j(tau_d) is the (rational) j-invariant of the class-number-one CM point of discriminant -d,
z = 1728/j, and chi = chi_D is the odd quadratic character in data/law_table_level1.csv.
Here A is the SLOPE and B the CONSTANT TERM (manuscript convention, not check_law.py's).
The series themselves come from B/A = (1 - E2*(tau)E4(tau)/E6(tau))/6, E2* = E2 - 3/(pi Im tau);
d = 163 gives Chudnovsky's 545140134 n + 13591409.
Checks every row for primes 7 <= p < PMAX (default 170), skipping primes dividing d, j, j-1728, A, B, D or c.
L(3-p, chi_D) = -B_{p-2,chi}/(p-2) (generalized Bernoulli number, B_1 = -1/2).  Pure Python + sympy.
"""
import csv, os, sys, math, sympy as sp
from fractions import Fraction as Fr

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 170
_B = {}


def bern(k):
    if k not in _B:
        b = sp.bernoulli(k)
        _B[k] = Fr(-1, 2) if k == 1 else Fr(int(b.p), int(b.q))
    return _B[k]


def L(D, p):
    k = p - 2
    f = abs(D)
    tot = sum(sp.kronecker_symbol(D, a) * sum(math.comb(k, i) * bern(i) * Fr(a, f) ** (k - i) for i in range(k + 1))
              for a in range(1, f + 1))
    return -f ** (k - 1) * tot / k


def vp(x, p):
    if x == 0:
        return 99
    a, b, v = x.numerator, x.denominator, 0
    while a % p == 0:
        a //= p; v += 1
    while b % p == 0:
        b //= p; v -= 1
    return v


def S(A, B, j, p):
    t, s = Fr(1), Fr(0)
    for n in range(p):
        s += t * (A * n + B)
        t *= Fr((6*n+1)*(6*n+2)*(6*n+3)*(6*n+4)*(6*n+5)*(6*n+6), (3*n+1)*(3*n+2)*(3*n+3)*(n+1)**3) / j
    return s


here = os.path.dirname(os.path.abspath(__file__))
for r in csv.DictReader(open(os.path.join(here, '..', 'data', 'law_table_level1.csv'))):
    d, j, D, c = int(r['d']), int(r['j']), int(r['chi=psi (disc)']), Fr(r['c'])
    A, B = map(int, r['polynomial'].replace('n', '').split('+'))
    bad = set(sp.primefactors(d * abs(j) * abs(j - 1728) * A * B * abs(D) * c.numerator * c.denominator)) | {2, 3, 5}
    good = fail = 0
    for p in sp.primerange(7, PMAX):
        if p in bad:
            continue
        if vp(S(A, B, j, p) - (B * sp.kronecker_symbol(D, p) * p + c * p ** 3 * L(D, p)), p) >= 4:
            good += 1
        else:
            fail += 1
    print(r['label'], r['polynomial'], 'z =', r['z'], 'D =', D, 'c =', c, ' holds for', good, 'primes, fails for', fail)
