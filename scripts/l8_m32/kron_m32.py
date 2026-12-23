#!/usr/bin/env python3
"""Round 11 (lem:L8kron): the chi_{-4}-twisted Kronecker limit at discriminant -32.
(1) Sturm check: r_[1,0,8](N) - r_[3,2,3](N) = 2 sum_{d|N} chi_{-4}(d) chi_8(N/d) for N <= 400
    (weight 1 on Gamma_0(32) with character chi_{-8}; the Sturm bound is 4).
(2) S = sum_C chi_{-4}(C) log(sqrt(y_C) |eta(z_C)|^2) = -(1/2) log(1+sqrt2), to 60 digits."""
import os, math
from mpmath import mp, mpf, sqrt, log, exp, pi, qp, mpc, nstr
mp.dps = 70
HERE = os.path.dirname(os.path.abspath(__file__))
def r(Q, N):
    a, b, c = Q; R = int(math.isqrt(4*N)) + 3
    return sum(1 for x in range(-R, R+1) for y in range(-R, R+1) if a*x*x + b*x*y + c*y*y == N)
def chim4(d): return 0 if d % 2 == 0 else (1 if d % 4 == 1 else -1)
def chi8(d): return 0 if d % 2 == 0 else (1 if d % 8 in (1, 7) else -1)
bad = [N for N in range(1, 401) if r((1, 0, 8), N) - r((3, 2, 3), N) != 2*sum(chim4(d)*chi8(N//d) for d in range(1, N+1) if N % d == 0)]
out = ['(1) theta_[1,0,8] - theta_[3,2,3] = 2 sum chi_{-4}(d) chi_8(N/d) q^N: mismatches for N <= 400: %s' % bad]
def f(Q):
    a, b, c = Q; z = mpc(-mpf(b)/(2*a), sqrt(32)/(2*a)); q = exp(2j*pi*z)
    eta = exp(2j*pi*z/24)*qp(q)
    return log(sqrt(z.imag)*abs(eta)**2)
S = f((1, 0, 8)) - f((3, 2, 3)); u = log(1+sqrt(2))
out.append('(2) S = %s, -(1/2) log(1+sqrt2) = %s, difference %s' % (nstr(S, 30), nstr(-u/2, 30), nstr(S + u/2, 3)))
print('\n'.join(out))
open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'families', 'motz', 'l8_kron_m32.txt'), 'w').write('\n'.join(out) + '\n')
