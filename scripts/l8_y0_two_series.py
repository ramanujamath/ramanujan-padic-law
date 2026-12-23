"""y = 0 for the L8 series 1/160 and 1/156832 (Corollary cor:L8y0 in sec/families.tex).

Theorem thm:L8archlog2 gives X_inf(1/64) = -log 2 (through Corollary cor:L8greenred(i)), so the constant c of
Proposition prop:L8arch is 1 exactly.  This script, independent of scripts/l8_arch_constants.py (it uses exact
integer q-series and mpmath, not PARI):

  (1) checks that tau_{1/64}, u_- = 1/2 + sqrt(-2)/4, u_+ = -1/6 + sqrt(-2)/12 have the h_8-values
      12+8sqrt2+8sqrt3+4sqrt6, -4-4sqrt2, -4+4sqrt2 of the points a, b, b' of Lemma lem:L8archcycle
      (so X_inf(1/64) = sqrt3 (G_8(a,b) - G_8(a,b')), as used in Corollary cor:L8greenred);
  (2) with c = 1 fixed, solves for p0 from the single equation X_inf(1/64; p0) = -log 2;
  (3) checks the other four rational series with that p0 (independent checks of c = 1);
  (4) computes |y| = |X_inf - b_inf(W_z)| / |b_inf(u_m)| for 1/160 and 1/156832 with c = 1.

X_inf(z; p0) = k_z (U_z - p0/(2 pi y_z)), k_z = 2*32*B*z/sqrt(P(z)), U_z = Re(E2 + E3/(2 pi y_z)),
E_j = sum g_n Q^n / n^j, g = 2 F theta x, with the L8 data of Lemma lem:famgeom.
Floating point (mpmath), not interval arithmetic.
Usage: python3 -I scripts/l8_y0_two_series.py [digits] -> data/anomalous/families/motz/l8_y0_two_series.txt
"""
import os
import sys
import mpmath as mp

D = int(sys.argv[1]) if len(sys.argv) > 1 else 320
mp.mp.dps = D + 30
N = int(1.75 * D) + 40          # terms; |q_z/q_u| <= 0.197 for the series used

def mul(a, b):
    c = [0] * (N + 1)
    for i, ai in enumerate(a):
        if ai:
            for j in range(N + 1 - i):
                c[i + j] += ai * b[j]
    return c

def inv(a):                       # a[0] = 1
    assert a[0] == 1
    b = [0] * (N + 1); b[0] = 1
    for n in range(1, N + 1):
        b[n] = -sum(a[k] * b[n - k] for k in range(1, n + 1))
    return b

def theta(a):
    return [k * c for k, c in enumerate(a)]

# P = prod (1-q^n)^{e_n}, eta_1^4 eta_2^-10 eta_4^2 eta_8^4
P = [0] * (N + 1); P[0] = 1
for n in range(1, N + 1):
    e = 4 - 10 * (n % 2 == 0) + 2 * (n % 4 == 0) + 4 * (n % 8 == 0)
    for _ in range(abs(e)):
        if e > 0:                 # multiply by (1 - q^n)
            for k in range(N, n - 1, -1):
                P[k] -= P[k - n]
        else:                     # divide by (1 - q^n)
            for k in range(n, N + 1):
                P[k] += P[k - n]
t = [0] + P[:N]
t2 = mul(t, t)
cub = [(1 if k == 0 else 0) - 12 * t[k] + 32 * t2[k] for k in range(N + 1)]
u = [(1 if k == 0 else 0) - 32 * t2[k] for k in range(N + 1)]
iu = inv(u)
x = mul(mul(t, cub), mul(iu, iu))
A = theta(t)[1:] + [0]            # theta t / q
Bs = mul(t, cub)[1:] + [0]        # t cub / q
F = mul(u, mul(A, inv(Bs)))
g = [2 * c for c in mul(F, theta(x))]
assert x[0] == 0 and x[1] == 1 and g[0] == 0

def xs(Q):
    return mp.fsum(x[n] * Q ** n for n in range(1, N + 1))

def dxs(Q):
    return mp.fsum(n * x[n] * Q ** (n - 1) for n in range(1, N + 1))

def E(Q, j):
    return mp.fsum(mp.mpf(g[n]) * Q ** n / mp.mpf(n) ** j for n in range(1, N + 1))

def point(z, B):
    z = mp.mpf(z)
    Q = z
    for _ in range(200):
        dQ = (xs(Q) - z) / dxs(Q)
        Q -= dQ
        if abs(dQ) < mp.mpf(10) ** (-(D + 20)):
            break
    y = -mp.log(abs(Q)) / (2 * mp.pi)
    k = 2 * 32 * B * z / mp.sqrt(1 - 48 * z + 512 * z ** 2)
    U = E(Q, 2) + E(Q, 3) / (2 * mp.pi * y)
    return dict(Q=Q, y=y, k=k, U=U)

def h8(tau):
    q = mp.exp(2j * mp.pi * tau)
    s = q ** -1
    n = 1
    while True:
        f = (1 - q ** (4 * n)) ** 12 / ((1 - q ** (2 * n)) ** 4 * (1 - q ** (8 * n)) ** 8)
        s *= f
        if abs(q) ** (2 * n) < mp.mpf(10) ** (-(D + 10)):
            break
        n += 1
    return s

out = [f'digits {D}, terms {N}; c = 1 fixed (Theorem thm:L8archlog2 via Corollary cor:L8greenred(i))']
r2, r3, r6 = mp.sqrt(2), mp.sqrt(3), mp.sqrt(6)

# (1) the points of Lemma lem:L8archcycle
p64 = point(mp.mpf(1) / 64, 6)
tau64 = 1j * p64['y']
um = mp.mpf(1) / 2 + 1j * r2 / 4
up = -mp.mpf(1) / 6 + 1j * r2 / 12
out.append(f'(1) tau_1/64 - sqrt(-6)/4 = {mp.nstr(abs(tau64 - 1j * r6 / 4), 5)}')
for name, tau, val in [('tau_1/64', tau64, 12 + 8 * r2 + 8 * r3 + 4 * r6), ('u_-', um, -4 - 4 * r2), ('u_+', up, -4 + 4 * r2)]:
    out.append(f'    h8({name}) - ({mp.nstr(val, 20)}) = {mp.nstr(abs(h8(tau) - val), 5)}')

# (2) p0 from 1/64 with c = 1
logW64 = -mp.log(2)
p0 = 2 * mp.pi * p64['y'] * (p64['U'] - logW64 / p64['k'])
G = mp.catalan
out.append(f'(2) p0 (from X_inf(1/64) = -log 2) - L(chi_-4,2)/2 = {mp.nstr(p0 - G / 2, 5)}')

def X(pt):
    return pt['k'] * (pt['U'] - p0 / (2 * pt['y'] * mp.pi))

# (3) the other rational series
rational = [('1/1600', 462, 3 * mp.log(2) - 2 * mp.log(5)), ('-1/128', 30, 2 * mp.log(2)),
            ('-1/768', 70, -mp.log(2) + mp.log(3)),
            ('-1/156800', 24882, mp.mpf(10) / 3 * mp.log(2) - 2 * mp.log(5) + mp.mpf(2) / 3 * mp.log(7))]
for zs, B, lw in rational:
    nu, de = map(int, zs.split('/'))
    pt = point(mp.mpf(nu) / de, B)
    out.append(f'(3) {zs:>10}: X_inf - log W_z = {mp.nstr(X(pt) - lw, 5)}')

# (4) the two quadratic series; b(a) = (log|a| - log|a'|)/(2 sqrt m)
def b(m, c0, c1):                 # a = c0 + c1 sqrt m
    s = mp.sqrt(m)
    return (mp.log(abs(c0 + c1 * s)) - mp.log(abs(c0 - c1 * s))) / (2 * s)

h = mp.mpf(1) / 2
quad = [('1/160', 6, 5, b(5, h, -h), b(5, h, -h)),
        ('1/156832', 2310, 29,
         -b(29, mp.mpf(5) / 2, -h) - mp.mpf(4) / 3 * b(29, mp.mpf(9) / 2, h) + mp.mpf(4) / 3 * b(29, -mp.mpf(9) / 2, h),
         b(29, mp.mpf(5) / 2, h))]
for zs, B, m, bW, bu in quad:
    pt = point(mp.mpf(1) / int(zs.split('/')[1]), B)
    yv = (X(pt) - bW) / bu
    out.append(f'(4) {zs:>10} (m={m}): |y| = {mp.nstr(abs(yv), 5)}, X_inf/b_inf(u_m) = {mp.nstr(X(pt) / bu, 12)}, |q_z| = {mp.nstr(abs(pt["Q"]), 8)}')

txt = '\n'.join(out)
print(txt)
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
d = os.path.join(ROOT, 'data', 'anomalous', 'families', 'motz')
os.makedirs(d, exist_ok=True)
open(os.path.join(d, 'l8_y0_two_series.txt'), 'w').write(txt + '\n')
