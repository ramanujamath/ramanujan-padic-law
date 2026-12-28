"""Necessary condition for a WZ pair from a Hou-Mu seed whose n-sum is the
1/8748 good side  sum (1+9n) (1/2)_n(1/3)_n(2/3)_n/n!^3 (-1/80)^n.

For F(n,k) = seed(k0+K n+k, params0 + B n) the mate G(n,0) = R(n)F(n,0) with R
rational, so G(n,0) has the same geometric ratio rho and the same power of n in
its term ratio as F(n,0).  For a Gamma factor Gamma(mu n + d)^e, mu != 0, the
contribution to the ratio is |mu|^(e mu) n^(e mu) (times (-1)^|mu| if mu<0).
Target: n-power 0, rho = -1/80.

Seeds: the seven of Theorem 2.1 (integer coefficients) -> v_5(rho) == 0 mod 5,
never -1 (checked below over a box, and proved in the paper's remark).
Tied seed (7): a_j=(A+j)/5 -> coefficients in (1/5)Z.
"""
from fractions import Fraction as Fr
from itertools import product
import sys

def vp(x, p):
    x = abs(x); v = 0
    n, d = x.numerator, x.denominator
    while n % p == 0: n //= p; v += 1
    while d % p == 0: d //= p; v -= 1
    return v

# seed (7) Gamma lines as coefficient dicts over (k,a,b,c,d,e,f), exponent
VARS = ['k','a','b','c','d','e','f']
def L(**kw): return {v: Fr(kw.get(v,0)) for v in VARS}
P = 'abcde'
lines = []
for x in P: lines.append((L(k=1, **{x:1}), +1))
lines.append((L(k=1, f=3, a=-1,b=-1,c=-1,d=-1,e=-1), +1))
for x in P: lines.append((L(k=1, f=1, **{x:-1}), -1))
lines.append((L(k=1, f=-2, a=1,b=1,c=1,d=1,e=1), -1))
for x in P:
    dct = {y:1 for y in P if y != x}; dct['f'] = -2
    lines.append((L(**dct), +1))
for i in range(5):
    for j in range(i+1,5):
        lines.append((L(**{P[i]:1, P[j]:1, 'f':-1}), -1))
SIGN_F = 1   # (-1)^f

def rho_power(Kn, An, Fn):
    """n-coefficients: k->Kn, a_j -> An/5 (tied), f -> Fn."""
    beta = {'k':Fr(Kn),'f':Fr(Fn)}
    for x in P: beta[x] = Fr(An,5)
    npow = Fr(0); sgn = (Fn % 2)  # (-1)^f
    vals = {}
    for (lam, e) in lines:
        mu = sum(lam[v]*beta[v] for v in VARS)
        if mu == 0: continue
        npow += e*mu
        if mu < 0: sgn += abs(mu)
        for p in (2,3,5,7,11,13):
            vals[p] = vals.get(p,Fr(0)) + e*mu*vp(mu,p)
        # other primes: record
        m = abs(mu); q = m.numerator*m.denominator
        for p in (2,3,5,7,11,13):
            while q % p == 0: q //= p
        if q != 1: vals['other'] = vals.get('other',0) + 1
    return npow, sgn, vals

if __name__ == '__main__':
    hits = []
    for Kn, An, Fn in product(range(-6,7), range(-25,26), range(-8,9)):
        npow, sgn, vals = rho_power(Kn, An, Fn)
        if npow != 0: continue
        if vals.get('other'): continue
        if sgn.denominator != 1: continue
        if vals.get(2) == -4 and vals.get(5) == -1 and all(vals.get(p,0) == 0 for p in (3,7,11,13)) and int(sgn) % 2 == 1:
            hits.append((Kn,An,Fn))
    print('tied seed (7): (K,A,F) with n-power 0 and rho = -1/80:', hits)
    # also report what rho values with v5 = -1 occur (to see what is reachable)
    reach = set()
    for Kn, An, Fn in product(range(-6,7), range(-25,26), range(-8,9)):
        npow, sgn, vals = rho_power(Kn, An, Fn)
        if npow != 0 or vals.get('other') or sgn.denominator != 1: continue
        if vals.get(5) == -1:
            r = Fr(1)
            for p in (2,3,5,7,11,13):
                r *= Fr(p)**int(vals.get(p,0)) if vals.get(p,0).denominator == 1 else 0
            reach.add((-1 if int(sgn)%2 else 1)*r)
    print('rho values with v_5 = -1 and n-power 0 reached:', sorted(reach)[:40], len(reach))

