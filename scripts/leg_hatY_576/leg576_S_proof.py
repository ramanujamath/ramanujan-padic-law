# Checks the proof of (S) (prop:leg576D), Leg32 at 1/576:
#  (i)  S_h = (8/3) sum_{k=1}^{p-1} C(2k,k)(-3/4)^k exactly;
#  (ii) Mattarei-Tauraso (39) at t=-4/3 in the rational form used: sum_{k<p} C(2k,k)(-3/4)^k == N/A^2 + 1 - (3/4)p^2 D (mod p^3),
#       D = Li2(3)-Li2(1/3)-Li2(-2)+Li2(2/3);
#  (iii) the final congruence 4ab-3b^2-4a^2/3 == 2Li2(1/3)+4Li2(2/3) (mod p);  (iv) (S) itself.
import sys
from fractions import Fraction as Fr
from math import comb
from sympy import primerange
def Li2(x, p): return sum(pow(x, k, p)*pow(k, -2, p) for k in range(1, p)) % p
def red(x, m): return x.numerator*pow(x.denominator, -1, m) % m
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 300
bad = []
for p in primerange(7, PMAX):
    h = (p-1)//2; P3 = p**3; i3 = pow(3, -1, p)
    S = sum(Fr((8*s+5)*comb(4*s+1, 2*s), s+1)*Fr(9, 16)**s for s in range(h))
    B = sum(comb(2*k, k)*Fr(-3, 4)**k for k in range(p))
    if S != Fr(8, 3)*(B-1): bad.append(('identity', p))
    A2, B3 = Fr(2)**(p-1), Fr(3)**(p-1)
    N = Fr(3, 2)*A2*B3+Fr(1, 2)*A2-Fr(9, 8)*B3**2+Fr(1, 8)-A2**2
    D = (Li2(3, p)-Li2(i3, p)-Li2(p-2, p)+Li2(2*i3 % p, p)) % p
    if (red(B, P3)-red(N/A2**2+1, P3)+red(Fr(3, 4), p)*p*p*D) % P3: bad.append(('MT39', p))
    a = ((pow(2, p-1, p*p)-1)//p) % p; b = ((pow(3, p-1, p*p)-1)//p) % p
    if (4*a*b-3*b*b-4*a*a*i3-2*Li2(i3, p)-4*Li2(2*i3 % p, p)) % p: bad.append(('final', p))
    qt3 = ((pow(3, p-1, p**4)-1)//p) % (p*p)
    rhs = (-2*p*qt3*pow(pow(4, p-1, P3), -1, P3)-4*pow(3, -1, P3)*p*p*(a*a-Li2(p-2, p))) % P3
    if red(S, P3) != rhs: bad.append(('S', p))
print('7 <= p <', PMAX, ' failures:', bad)
