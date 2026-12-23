#!/usr/bin/env python3
"""Round 7 (obs:L8unfold): unfolding of the doubly twisted average of prop:L8gkz.
S = sum_{z1 in Heeg_8(D)} sum_{w in {a,b,u+,u-}} chi_{-8}(z1) chi_{-4}(w) sum_{gamma in Gamma_0(8)/+-1} Q_1(cosh d(z1, gamma w)).
For CM points of forms Q1, Q2, cosh d(z_{Q1}, z_{Q2}) = (2 A1 C2 + 2 C1 A2 - B1 B2)/sqrt(D1 D2) = m/sqrt(D1 D2), m in Z.
So S = sum_m N(m) Q_1(m/sqrt(D1 D2)), N(m) = signed count of pairs with pairing m (enumeration as in l8_green_identification.G2).
Usage: python3 unfold.py [MMAX=20000]"""
import sys, math, os
from collections import defaultdict
from mpmath import mp, mpf, sqrt, log, nstr
HERE = os.path.dirname(os.path.abspath(__file__))
mp.dps = 30
MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
def counts(z, w, T, sqD):
    zf = complex(z); wf = complex(w); yf = zf.imag; vf = wf.imag
    out = defaultdict(int)
    C = int(math.sqrt(2*T*yf*vf)/(8*vf)) + 2
    for c8 in range(0, C+1):
        c = 8*c8
        dmax = int(math.sqrt(2*T/(yf*vf)) + abs(c*wf.real) + 3) if c8 else 1
        for d in range(-dmax, dmax+1):
            if math.gcd(c, d) != 1: continue
            if c == 0 and d != 1: continue
            if c8 == 0: a, b0 = 1, 0
            else:
                a = pow(d, -1, c) if c > 1 else 1; b0 = (a*d-1)//c
            cw = c*wf + d; g0 = (a*wf + b0)/cw; im = vf/abs(cw)**2
            R2 = 2*yf*im*(T-1) - (zf.imag - g0.imag)**2
            if R2 < 0: continue
            R = math.sqrt(R2)
            for k in range(math.ceil(zf.real-g0.real-R), math.floor(zf.real-g0.real+R)+1):
                cd = 1 + abs(zf-g0-k)**2/(2*yf*im)
                m = round(cd*sqD)
                assert abs(cd*sqD - m) < 1e-6, (cd*sqD)
                out[m] += 1
    return out
def chi(Q, d):
    A, B, C = Q
    for x in range(-8, 9):
        for y in range(-8, 9):
            n = A*x*x + B*x*y + C*y*y
            if n > 0 and n % 2:
                if d == -8: return 1 if n % 8 in (1, 3) else -1
                return 1 if n % 4 == 1 else -1
r2 = 2**0.5
W = [((8, 0, 1), complex(0, r2/4)), ((24, -16, 3), complex(1/3, r2/12)), ((24, 8, 1), complex(-1/6, r2/12)), ((8, -8, 3), complex(0.5, r2/4))]
res = []
for D1, reps, target in ((-96, [(8, 0, 3), (8, 8, 5), (24, 0, 1), (24, 24, 7), (40, -32, 7), (40, -8, 1), (56, -32, 5), (56, -24, 3)], 8*log(1+sqrt(2))/sqrt(3)),
                         (-352, [(8, 0, 11), (8, 8, 13), (88, 0, 1), (88, 88, 23), (104, -96, 23), (104, -8, 1), (184, -96, 13), (184, -88, 11)], 8*(2*log(9+4*sqrt(2)) - log(49) - log(1+sqrt(2)))/sqrt(11))):
    DD = 32*abs(D1); sqD = math.sqrt(DD); T = MMAX/sqD
    N = defaultdict(int)
    for Q1 in reps:
        A, B, C = Q1; z = complex(-B/(2*A), math.sqrt(-D1)/(2*A))
        for Q2, w in W:
            sgn = chi(Q1, -8)*chi(Q2, -4)
            for m, k in counts(z, w, T, sqD).items():
                N[m] += sgn*k
    r = sqrt(DD); s = mpf(0)
    for m in sorted(N):
        if N[m]: s += N[m]*(mpf(m)/r/2*log((m+r)/(m-r)) - 1)
    res.append((D1, N, s, target, r))
    print('D1 = %d: sum over m <= %d: %s; target %s; difference %s' % (D1, MMAX, nstr(s, 12), nstr(target, 12), nstr(s-target, 3)))
    nz = [(m, N[m]) for m in sorted(N) if N[m]]
    print('   nonzero N(m), m = 32k, listed as (k, k^2 - %d, N):' % (DD//1024), [(m//32, (m//32)**2 - DD//1024, n) for m, n in nz[:30]])
