# Checks Proposition prop:leg576Fp: the expansion of the truncated logarithm mod p^2, Li2(1/2) = -q_p(2)^2/2,
# and the F_p congruence (3) for A_p, at primes 11 <= p < PMAX.
import sys
from fractions import Fraction as Fr
from sympy import primerange, binomial as C, bernoulli, Rational
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
def Li2(x, p): return sum(pow(x, k, p)*pow(k, -2, p) for k in range(1, p)) % p
def Lval(p):   # L(3-p, chi_-4) mod p
    n = p-2; v = -Rational(4)**(p-3)*(bernoulli(n, Rational(1, 4))-bernoulli(n, Rational(3, 4)))/(p-2)
    return int(v.p*pow(int(v.q), -1, p)) % p
def red(x, m): return x.numerator*pow(x.denominator, -1, m) % m
bad = []
for p in primerange(11, PMAX):
    h = (p-1)//2; inv = lambda a: pow(a % p, -1, p); P2 = p*p
    for x in (Fr(1, 2), Fr(-1, 2)):
        Lx = sum(x**k/k for k in range(1, p)); Qx = (1-x**p-(1-x)**p)/p
        if red(Lx, P2) != (red(Qx, P2)-p*Li2(red(1-x, p), p)) % P2: bad.append(('log', p))
    q2 = red(Fr(2**(p-1)-1, p), p)
    if Li2(inv(2), p) != (-q2*q2*inv(2)) % p: bad.append(('Li2(1/2)', p))
    Hn = [0]
    for t in range(1, p): Hn.append((Hn[-1]+inv(t)) % p)
    A = 0
    for M in range(1, h+1):
        pre = 2*(-1)**M*inv(M*int(C(h, M)))
        for j in range(M):
            A += pre*pow(2, j, p)*int(C(2*M-1, j) % p)*int(C(h, j) % p)*(Hn[M-1]*inv(2)-Hn[j])
    chi = 1 if p % 4 == 1 else -1
    if A % p != (Li2(p-2, p)+3*Li2(2*inv(3), p)-8*chi*Lval(p)) % p: bad.append(('A_p', p))
print('11 <= p <', PMAX, ' failures:', bad)
