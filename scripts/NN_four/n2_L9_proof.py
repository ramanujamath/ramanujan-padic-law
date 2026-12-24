"""(N2) for L9 (lem:apleg, thm:N2L9 in sec/digits.tex, after obs:N11039sums).
 (1) lem:apleg exact: sum_s (-1)^s c_s/(x+s) = (-1)^m prod_{i=1}^m (x-i)/prod_{i=0}^m (x+i) (symbolic, m<=12),
     sum_s (-1)^s c_s H2_s = 2(-1)^m Alt_m (m<=60), with c_s = C(m,s)C(m+s,s), Alt_m = sum_{k<=m} (-1)^{k-1}/k^2;
     the two Legendre inputs: (1-P_m(x))/(1-x) = sum_{k<m}(2k+1)(H_m-H_k)P_k(x) and int_0^1 P_k(2t-1) log t dt = (-1)^{k+1}/(k(k+1)) (k<=12);
 (2) the binomial form: G-sum = sum_s (-m)_s(m+1-2e)_s/(1-e)_s^2 with e=p/3 (exact, p<200);
 (3) G-sum == chi[1 + 2eH_m + e^2(2H_m^2 + H2_{m//2})] mod p^3 and Lehmer's H_{p/3} mod p^2, p<PMAX;
 (4) (N2'_L9): 3^{p-1} G-sum == chi + 3/2 p^2 L mod p^3, p<PMAX."""
import sys
from fractions import Fraction as Fr
from math import comb
import sympy as sp
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
def primes(lo, hi):
    return [q for q in range(max(lo, 2), hi) if all(q % r for r in range(2, int(q ** .5) + 1))]
def Lm3(p):
    chi = 1 if p % 3 == 1 else -1
    h = sum(pow(i * i, -1, p) for i in range(1, p // 3 + 1)) % p
    return h * 2 * chi * pow(9, -1, p) % p, chi
def H(n, s=1): return sum(Fr(1, i ** s) for i in range(1, n + 1))
def poch(a, k):
    r = Fr(1)
    for i in range(k): r *= a + i
    return r

# (1)
x, t = sp.symbols('x t')
ok1 = all(sp.simplify(sum((-1)**s*comb(m, s)*comb(m+s, s)/(x+s) for s in range(m+1))
          - (-1)**m*sp.prod([x-i for i in range(1, m+1)])/sp.prod([x+i for i in range(m+1)])) == 0 for m in range(0, 13))
ok2 = all(sum((-1)**s*comb(m, s)*comb(m+s, s)*H(s, 2) for s in range(m+1)) == 2*(-1)**m*sum(Fr((-1)**(k-1), k*k) for k in range(1, m+1)) for m in range(0, 61))
ok3 = all(sp.expand(sp.cancel((1-sp.legendre(m, x))/(1-x)) - sum((2*k+1)*(sp.Rational(H(m).numerator, H(m).denominator) - sp.Rational(H(k).numerator, H(k).denominator))*sp.legendre(k, x) for k in range(m))) == 0 for m in range(1, 13))
ok4 = all(sp.integrate(sp.expand(sp.legendre(k, 2*t-1))*sp.log(t), (t, 0, 1)) == sp.Rational((-1)**(k+1), k*(k+1)) for k in range(1, 13))
say('(1) partial fractions m<=12:', ok1, '; sum c_s H2_s = 2(-1)^m Alt_m, m<=60:', ok2, '; Christoffel-Darboux sum m<=12:', ok3, '; log integrals k<=12:', ok4)

# (2)
ok = tot = 0
for p in primes(7, 200):
    m = p // 3; e = Fr(p, 3); r = p - 3*m
    A = sum(poch(Fr(1, 3)-e, s)*poch(Fr(2, 3)-e, s)/poch(1-e, s)**2 for s in range(m+1))
    B = sum(poch(-m, s)*poch(m+1-2*e, s)/poch(1-e, s)**2 for s in range(m+1))
    tot += 1; ok += (A == B)
say('(2) G-sum in binomial form, 7<=p<200:', ok, '/', tot)

# (3), (4)
res = dict(exp=0, lehmer=0, N2=0); tot = 0
for p in primes(7, PMAX):
    M = p**3; L, chi = Lm3(p); m = p // 3
    e = p * pow(3, -1, M) % M   # e = p/3 mod p^3
    # G-sum mod p^3: terms (-m)_s (m+1-2e)_s/(1-e)_s^2 ; all factors p-adic units
    g = 1; G = 1
    for s in range(1, m+1):
        g = g * (s-1-m) % M * ((m+s-2*e) % M) % M * pow((s-e)**2 % M, -1, M) % M
        G = (G + g) % M
    Hm = sum(pow(i, -1, M) for i in range(1, m+1)) % M
    H2h = sum(pow(i*i, -1, M) for i in range(1, m//2+1)) % M
    pred = chi*(1 + 2*e*Hm + e*e % M*(2*Hm*Hm + H2h)) % M
    res['exp'] += (G - pred) % M == 0
    Q = ((pow(3, p-1, p**4)-1)//p) % (p*p); q = Q % p
    res['lehmer'] += (Hm - (-3*Q*pow(2, -1, p*p) + 3*p*q*q*pow(4, -1, p*p) - 3*chi*p*L*pow(2, -1, p*p))) % (p*p) == 0
    res['N2'] += (pow(3, p-1, M)*G - chi - 3*p*p*L*pow(2, -1, p)) % M == 0
    tot += 1
say('(3),(4) at the', tot, 'primes 7<=p<%d:' % PMAX, res)
open('/home/claude/ramanujan-padic-law/data/anomalous/outside/n2_L9_proof.txt', 'w').write('\n'.join(out) + '\n')
