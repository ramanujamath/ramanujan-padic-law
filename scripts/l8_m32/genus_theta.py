#!/usr/bin/env python3
"""Round 7 (obs:L8genustheta): the genus-twisted theta series of discriminants -96, -352 (chi_{-8}) and -32 (chi_{-4})
against the Hecke Eisenstein coefficients sum_{d|n} chi_{D1}(d) chi_{D2}(n/d) of the splitting D = D1 D2."""
import os, math
HERE = os.path.dirname(os.path.abspath(__file__))
from sympy import jacobi_symbol, divisors
def kron(D, n):
    # Kronecker symbol (D/n) for n > 0
    from sympy.ntheory import legendre_symbol
    res = 1
    m = n
    while m % 2 == 0:
        m //= 2
        if D % 2 == 0: return 0
        res *= 1 if D % 8 in (1, 7) else -1
    if m > 1: res *= jacobi_symbol(D % m, m)
    return res
def forms(D):
    L = []; a = 1
    while 3*a*a <= -D:
        for b in range(-a+1, a+1):
            if (b*b - D) % (4*a) == 0:
                c = (b*b - D)//(4*a)
                if c < a or math.gcd(math.gcd(a, b), c) != 1: continue
                if c == a and b < 0: continue
                L.append((a, b, c))
        a += 1
    return L
def reps(Q, NMAX):
    a, b, c = Q; r = [0]*(NMAX+1); R = int(math.isqrt(4*NMAX)) + 3
    for x in range(-R, R+1):
        for y in range(-R, R+1):
            n = a*x*x + b*x*y + c*y*y
            if 0 < n <= NMAX: r[n] += 1
    return r
def chi_form(Q, d):
    a, b, c = Q
    for x in range(-8, 9):
        for y in range(-8, 9):
            n = a*x*x + b*x*y + c*y*y
            if n > 0 and math.gcd(n, 2*abs(d)) == 1:
                return kron(d, n)
out = []
def say(*x):
    s = ' '.join(str(y) for y in x); print(s); out.append(s)
NMAX = 400
for D, D1 in ((-96, -8), (-352, -8), (-32, -4)):
    D2 = D//D1
    F = forms(D)
    chis = [chi_form(Q, D1) for Q in F]
    th = [0]*(NMAX+1)
    for Q, c in zip(F, chis):
        r = reps(Q, NMAX)
        for n in range(NMAX+1): th[n] += c*r[n]
    eis = [0] + [sum(kron(D1, d)*kron(D2, n//d) for d in divisors(n)) for n in range(1, NMAX+1)]
    # compare on n coprime to 2 and on all n
    ratio = None; bad_odd = []; bad_all = []
    for n in range(1, NMAX+1):
        if eis[n] == 0 and th[n] == 0: continue
        if ratio is None and eis[n]: ratio = th[n]/eis[n]
        if eis[n]*ratio != th[n]:
            (bad_odd if n % 2 else bad_all).append((n, th[n], eis[n]))
    say('D = %d = (%d)(%d): classes %s, chi = %s; theta_chi = %s * Eisenstein: mismatches at odd n: %d, at even n: %d (first even: %s)' % (D, D1, D2, F, chis, ratio, len(bad_odd), len(bad_all), bad_all[:4]))
open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'families', 'motz', 'l8_genus_theta.txt'), 'w').write('\n'.join(out) + '\n')
