"""Checks that the test sections of tests2.py lie in I(chi)^{K(8)}: F(m(al) n(be) k) = chi_v(al1) chi_v(al2) F(k)."""
from rank2 import *
import random
rng = random.Random(11)
def inv8(x): return pow(x % 8, -1, 8)
def mul(k, l):
    a, b, c, d = k; e, f, g, h = l
    return ((a*e+b*g) % 64, (a*f+b*h) % 64, (c*e+d*g) % 64, (c*f+d*h) % 64)
def chi(a): return 1 if a % 8 in (1, 7) else -1
def randk():
    while True:
        a, b, c = rng.randrange(64), rng.randrange(64), rng.randrange(64)
        if a % 2:
            d = ((1+b*c)*pow(a, -1, 64)) % 64; return (a, b, c, d)
bad = tot = 0
for _ in range(40):
    X0, c = sample(rng, 4)
    k1, k2 = randk(), randk()
    base = Fsec_fast(X0, c, 4, k1, k2)
    for _ in range(4):
        al = [rng.choice([1, 3, 5, 7]) + 8*rng.randrange(8) for _ in range(2)]
        be = [rng.randrange(64) for _ in range(2)]
        b1 = mul((al[0], 0, 0, pow(al[0], -1, 64)), (1, be[0], 0, 1))
        b2 = mul((al[1], 0, 0, pow(al[1], -1, 64)), (1, be[1], 0, 1))
        val = Fsec_fast(X0, c, 4, mul(b1, k1), mul(b2, k2))
        tot += 1
        if val != chi(al[0])*chi(al[1])*base: bad += 1
    # right K(8): multiply by k' = 1 mod 8
    kp = (1+8*rng.randrange(8), 8*rng.randrange(8), 8*rng.randrange(8), None)
    kp = (kp[0], kp[1], kp[2], ((1+kp[1]*kp[2])*pow(kp[0], -1, 64)) % 64)
    tot += 1
    if Fsec_fast(X0, c, 4, mul(k1, kp), k2) != base: bad += 1
print('equivariance checks:', tot, 'failures:', bad)
