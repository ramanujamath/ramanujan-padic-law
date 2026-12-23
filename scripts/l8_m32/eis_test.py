#!/usr/bin/env python3
"""Round 7 (obs:L8eisfit): the doubly twisted average
V(n) = sum_{z in Heeg_8(-32n)} chi_{-8}(z) G_2(z, Z_{-4}),  Z_{-4} = a - b + u_+ - u_-,
over all Heegner points of level 8 and discriminant -32n (both residues of B mod 16), by lattice sums.
For n = 3, 11 this is 8 G^eps(tau_{z'}, u_-) (prop:L8gkz).  Usage: python3 eis_test.py n1 n2 ... [T=...]"""
import sys, os, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from l8_green_identification import G2
import mpmath as mp
args = [a for a in sys.argv[1:] if not a.startswith('T=')]
T = float(([a[2:] for a in sys.argv[1:] if a.startswith('T=')] or ['4000'])[0])
def kron(D, n):
    from sympy import jacobi_symbol
    r = 1; m = n
    while m % 2 == 0:
        m //= 2; r *= 1 if D % 8 in (1, 7) else -1
    return r*(jacobi_symbol(D % m, m) if m > 1 else 1)
def chi(Q, d):
    A, B, C = Q
    for x in range(-12, 13):
        for y in range(-12, 13):
            v = A*x*x + B*x*y + C*y*y
            if v > 0 and math.gcd(v, 2*abs(d)) == 1: return kron(d, v)
def reduce(Q):
    a, b, c = Q
    while True:
        if c < a: a, b, c = c, -b, a
        elif abs(b) > a or (abs(b) == a and b < 0):
            k = (a - b)//(2*a); b, c = b + 2*a*k, a*k*k + b*k + c
        else:
            if a == c and b < 0: b = -b
            return (a, b, c)
def heegner(D):
    # one Gamma_0(8) representative for each (SL2 class, beta mod 16); classes counted by reduce + beta
    seen = {}; A = 8
    while len(seen) < 1000 and A < 8*400:
        for B in range(-A, A):
            if (B*B - D) % (4*A): continue
            C = (B*B - D)//(4*A)
            if math.gcd(math.gcd(A, B), C) != 1: continue
            key = (reduce((A, B, C)), B % 16)
            if key not in seen: seen[key] = (A, B, C)
        A += 8
    return list(seen.values())
r2 = 2**0.5
W = [((8, 0, 1), complex(0, r2/4)), ((24, -16, 3), complex(1/3, r2/12)), ((24, 8, 1), complex(-1/6, r2/12)), ((8, -8, 3), complex(0.5, r2/4))]
Wsgn = [chi(Q, -4) for Q, _ in W]
for n in map(int, args):
    D = -32*n; H = heegner(D)
    V = 0.0
    for Q in H:
        A, B, C = Q; z = complex(-B/(2*A), math.sqrt(-D)/(2*A))
        s = chi(Q, -8)
        V += s*sum(e*G2(z, w, T) for e, (_, w) in zip(Wsgn, W))
    print('n = %d: %d Heegner points; V = %.10f; sqrt(n) V = %.10f; sqrt(n) V / log(1+sqrt2) = %.8f' % (n, len(H), V, math.sqrt(n)*V, math.sqrt(n)*V/math.log(1+r2)), flush=True)
