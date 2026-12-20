"""prop:L8sigma in sec/digits.tex: s_{p-1}/p == -chi_{-4}(p) E_{p-3}/4 (mod p) for L8.
 (A) Symbolic: Q1 = sum_{xi=+-1, eta=+-i} Z(xi,eta) and Q2 = sum_{x=+-i, y in mu_4} Z(x,y), Z(x,y) = sum_{0<j<k<p} x^k y^j/(jk),
     from the two-variable congruence of rem:p3L8(12), the stuffle Z(x,1) = -L2(x) - Z(1,x), and the values of L1, L2 used in
     the proof (MT11 Thm 4.2, (R3), lem:L8Euler); expected Q1 == 3q^2/2 - chi E, Q2 == q^2 - chi E.
 (B) Numerical, each step of the proof, primes 5 <= p < P: t(p-1,k)/p^2 formulas, the decomposition 4 sigma == -chi E/2 + I,
     F_r == chi q/2, O_r == q, S1 == (chi/4) Q1, S2 == -(chi/2) Q2, the values of Q1, Q2, and sigma itself.
Usage: python3 sigma_proof.py [P]  (default 500) -> data/anomalous/outside/conjB_L8_sigma_proof.txt
"""
import sys, os
import sympy as sp
from math import comb
from sympy import primerange, euler
HERE = os.path.dirname(os.path.abspath(__file__))
P = int(sys.argv[1]) if len(sys.argv) > 1 else 500
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
# (A)
I = sp.I; q, E, chi = sp.symbols('q E chi')
ip = lambda y: y if y in (1, -1) else chi * y          # y^p for y in mu_4
def L1(y):
    return 0 if y == 1 else (-2 * q if y == -1 else -sp.Rational(1, 2) * (1 - ip(y)) * q)
TAB = {0: 0, 1: 0, -1: 0, 2: -q**2, sp.Rational(1, 2): -q**2 / 2,
       1 + I: -q**2 / 8 * (1 + I * chi) + chi * E / 2, 1 - I: -q**2 / 8 * (1 - I * chi) + chi * E / 2,
       (1 + I) / 2: -q**2 / 8 + (chi + I) * E / 4, (1 - I) / 2: -q**2 / 8 + (chi - I) * E / 4,
       I: (chi + I) * E / 2, -I: (chi - I) * E / 2}
def L2(t):
    t = sp.nsimplify(sp.expand(t))
    for k, v in TAB.items():
        if sp.simplify(t - k) == 0: return v
    raise ValueError(t)
def Z(x, y):
    if y == 1: return 0 if x == 1 else -L2(x) - Z(1, x)
    c = sp.nsimplify(y / (y - 1))
    return -ip(y) * L2(1 - x) + (ip(y) - 1) * (L2(sp.expand(c * (1 - x))) - L2(c)) + L1(y) * L1(x)
def red(e):
    e = sp.expand(e)
    for _ in range(4): e = sp.expand(e.subs(chi**2, 1).subs(chi**3, chi))
    return sp.simplify(e)
Q1s = red(sum(Z(a, b) for a in (1, -1) for b in (I, -I))); Q2s = red(sum(Z(a, b) for a in (I, -I) for b in (1, -1, I, -I)))
say('(A) Q1 ==', Q1s, '; Q2 ==', Q2s, '; I = -q^2/8 - q^2/2 + (Q1+Q2)/4 ==', red(-q**2 / 8 - q**2 / 2 + (Q1s + Q2s) / 4))
# (B)
iv = lambda a, p: pow(a % p, -1, p)
def rec(n): return 2 * (2 * n - 1) * (12 * n * n - 12 * n + 4), 128 * (n - 1) * (2 * n - 3) * (2 * n - 1)
cnt = {}; n = 0
for p in primerange(5, P):
    n += 1; r = (p - 1) // 2; chi_ = 1 if p % 4 == 1 else -1; E_ = int(euler(p - 3)) % p
    q_ = (pow(2, p - 1, p * p) - 1) // p % p
    a = [(-1) ** j * iv(2 * j + 1, p) % p for j in range(r)]
    H = [0] * p; O = [0] * (r + 1)
    for k in range(1, p): H[k] = (H[k - 1] + iv(k, p)) % p
    for l in range(1, r + 1): O[l] = (O[l - 1] + iv(2 * l - 1, p)) % p
    Fr = sum(a) % p
    t = lambda k: comb(2 * p - 2, p - 1) * comb(p - 1, k) * comb(2 * k, k) * comb(2 * (p - 1 - k), p - 1 - k)
    c_t = all(t(k) % p**2 == 0 and (t(k) // p**2 - a[k]) % p == 0 for k in range(r)) and \
          all(t(k) % p**2 == 0 and (t(k) // p**2 - a[p - 1 - k]) % p == 0 for k in range(r + 1, p)) and (t(r) + chi_ * p) % p**2 == 0
    S1 = sum(a[j] * O[j] for j in range(r)) % p
    S2 = sum(a[j] * H[(r - 1 - j) // 2] for j in range(r)) % p
    Iv = (-Fr * Fr * iv(2, p) - chi_ * O[r] * Fr + chi_ * S1 - chi_ * iv(2, p) * S2) % p
    Q1 = 0; acc = 0
    for b in range(1, r + 1): Q1 = (Q1 + acc * iv(b, p)) % p; acc = (acc + (-1) ** b * iv(b, p)) % p
    Q2 = sum((-1) ** x * H[(x + 1) // 2 - 1] * iv(x, p) for x in range(1, r + 1)) % p
    S = [0, 1]; M = p**2
    for k in range(2, p):
        Pk, Qk = rec(k); S.append((Pk * S[-1] - Qk * S[-2]) * pow(k**3, -1, M) % M)
    sig = S[p - 1] // p % p if S[p - 1] % p == 0 else None
    checks = {'t/p^2': c_t,
              'decomp': sig is not None and (4 * sig - (-chi_ * E_ * iv(2, p) + Iv)) % p == 0,
              'F_r,O_r': Fr == chi_ * q_ * iv(2, p) % p and O[r] == q_,
              'S1,S2': S1 == chi_ * iv(4, p) * Q1 % p and S2 == (-chi_ * iv(2, p) * Q2) % p,
              'Q1,Q2': Q1 == (3 * iv(2, p) * q_ * q_ - chi_ * E_) % p and Q2 == (q_ * q_ - chi_ * E_) % p,
              'sigma': sig is not None and sig == (-chi_ * E_ * iv(4, p)) % p}
    for k, v in checks.items(): cnt[k] = cnt.get(k, 0) + bool(v)
say(f'(B) primes 5 <= p < {P}:', ', '.join(f'{k} {v}/{n}' for k, v in cnt.items()))
open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'outside', 'conjB_L8_sigma_proof.txt'), 'w').write('\n'.join(out) + '\n')
