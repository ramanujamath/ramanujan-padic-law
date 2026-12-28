"""Random check of the two identities used in rem:leg8748houmu(3) for the tied
seed (7): the power of n in the term ratio is 0, and for 5 ∤ alpha,
v_5(rho) = 5*phi - 2*s + (terms divisible by 5), s = sum of the n-coefficients of a..e."""
import random
from fractions import Fraction as Fr
from filter_rho import lines, VARS, P, vp
random.seed(1)
bad = 0
for t in range(20000):
    K = random.randint(-6,6); al = random.choice([x for x in range(-20,21) if x % 5]); ph = random.randint(-8,8)
    ms = [random.randint(-5,5) for _ in range(5)]
    beta = {'k':Fr(K),'f':Fr(ph)}
    for x,m in zip(P,ms): beta[x] = Fr(al,5)+m
    s = sum(beta[x] for x in P)
    npow = Fr(0); v5 = Fr(0)
    for lam,e in lines:
        mu = sum(lam[x]*beta[x] for x in VARS)
        if mu == 0: continue
        npow += e*mu; v5 += e*mu*vp(mu,5)
    if npow != 0 or (v5 - (-2*s)) % 5 != 0: bad += 1
print('violations of npow=0 or v5 == -2s mod 5:', bad, 'of 20000')
