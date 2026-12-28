"""Wider rho filter for seed (7) with a_j = (A0+j)/5 + (alpha/5 + m_j) n,
k = k0 + K n, f = f0 + phi n.  (By the symmetry of seed (7) in a..e and its
universal property, every such substitution has a WZ mate.)  Only the
multiset of n-coefficients of a..e matters for rho and the n-power."""
from fractions import Fraction as Fr
from itertools import product, combinations_with_replacement
import math
from filter_rho import lines, VARS, P, vp

def stats(beta):
    npow = Fr(0); sgn = Fr(0); v = {}
    for (lam, e) in lines:
        mu = sum(lam[x]*beta[x] for x in VARS)
        if mu == 0: continue
        npow += e*mu
        if mu < 0: sgn += abs(mu)
        m = abs(mu)
        for p in (2,3,5,7,11,13,17,19,23):
            v[p] = v.get(p,Fr(0)) + e*mu*vp(m,p)
    return npow, sgn, v

hits = []; reach = {}
for K, al, ph in product(range(-4,5), range(-12,13), range(-6,7)):
    for ms in combinations_with_replacement(range(-3,4), 5):
        b = [Fr(al,5)+m for m in ms]
        # quick float test for n-power
        beta = {'k':Fr(K),'f':Fr(ph)}
        for x,bb in zip(P,b): beta[x] = bb
        npow, sgn, v = stats(beta)
        if npow != 0 or sgn.denominator != 1: continue
        if any(val.denominator != 1 for val in v.values()): continue
        if v.get(5) != -1: continue
        r = Fr(1)
        for p,val in v.items(): r *= Fr(p)**int(val)
        r *= -1 if int(sgn+ph) % 2 else 1
        reach[r] = reach.get(r,0)+1
        if r == Fr(-1,80): hits.append((K,al,ph,ms))
print('hits rho=-1/80:', hits[:20], len(hits))
small = sorted((r for r in reach if r.numerator.bit_length()<40 and r.denominator.bit_length()<40), key=lambda r: abs(math.log(abs(r))))
print('reachable rho with v5=-1 (small ones):', [str(r) for r in small[:60]], len(reach))
