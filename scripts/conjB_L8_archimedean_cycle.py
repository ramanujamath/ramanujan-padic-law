"""Checks for lem:L8archcycle (sec/digits.tex): the log 2 integral as a difference of Gamma_0(8) Green functions
along one Galois orbit of CM pairs.
h8 = eta(4t)^12/(eta(2t)^4 eta(8t)^8) (Hauptmodul of Gamma_0(8), rational q-expansion); a = tau_3/2, a' = W_2(tau_3)/2,
b = w/2, b' = E(w)/2 with tau_3 = i sqrt(3/2), w = 1 + i/sqrt2, E = [[1,-1],[2,-1]].
(1) h8(a) = 12+8sqrt2+8sqrt3+4sqrt6, h8(a') = 12-8sqrt2+8sqrt3-4sqrt6, h8(b) = -4-4sqrt2, h8(b') = -4+4sqrt2 (60 digits);
(2) with G8 = -2 sum_{Gamma_0(8)/+-1} Q_1(cosh d), the lattice sums (cosh d <= 40000) give
    -sqrt3 (G8(a,b) - G8(a,b')) = log 2 and G8(a',b') = G8(a,b), G8(a',b) = G8(a,b').
Run: python3 scripts/conjB_L8_archimedean_cycle.py   (a few minutes)."""
import math
import numpy as np
from mpmath import mp, mpf, exp, pi, sqrt, qp, j as I, nstr
mp.dps = 60
ok = True
def chk(name, good, info=''):
    global ok
    ok &= bool(good); print(f'{name:70s} {"ok" if good else "FAIL"} {info}')
def eta(t):
    q = exp(2*pi*I*t); return exp(2*pi*I*t/24)*qp(q)
h8 = lambda t: eta(4*t)**12/(eta(2*t)**4*eta(8*t)**8)
t3 = I*sqrt(mpf(3)/2); w = 1+I/sqrt(2); Ew = (w-1)/(2*w-1)
r2, r3, r6 = sqrt(2), sqrt(3), sqrt(6)
exact = {'a': (t3/2, 12+8*r2+8*r3+4*r6), "a'": ((-1/(2*t3))/2, 12-8*r2+8*r3-4*r6), 'b': (w/2, -4-4*r2), "b'": (Ew/2, -4+4*r2)}
for k, (t, v) in exact.items():
    chk(f'(1) h8({k}) = {nstr(v, 15)}', abs(h8(t)-v) < mpf(10)**-50)
Q1 = lambda c: 0.5*c*np.log((c+1)/(c-1))-1
def GN(N, z, w, T=40000):
    y0, x0 = z.imag, z.real; tot = 0.0
    def orbit(wp):
        yw = wp.imag; xw = wp.real-x0; val = (T-1)*2*y0*yw-(y0-yw)**2
        if val < 0: return 0.0
        R = math.sqrt(val); n = np.arange(math.floor(-xw-R), math.ceil(-xw+R)+1)
        ch = 1+((xw+n)**2+(y0-yw)**2)/(2*y0*yw); m = (ch <= T) & (ch > 1+1e-12)
        return Q1(ch[m]).sum()
    tot += orbit(w); c = N
    while c <= 4000:
        dmax = int(math.sqrt(4*T*w.imag/y0)+2+abs(x0)*c+abs(w.real)*c)
        if y0*c*c*w.imag/2 > 4*T: break
        for d in range(-dmax-3*c, dmax+3*c+1):
            if math.gcd(c, d) != 1: continue
            a = pow(d, -1, c); b = (a*d-1)//c
            tot += orbit((a*w+b)/(c*w+d))
        c += N
    return tot
P = {k: complex(v[0]) for k, v in exact.items()}
G = {(x, y): -2*GN(8, P[x], P[y]) for x, y in [('a', 'b'), ("a'", "b'"), ('a', "b'"), ("a'", 'b')]}
val = -math.sqrt(3)*(G[('a', 'b')]-G[('a', "b'")])
chk('(2) -sqrt3 (G8(a,b) - G8(a,b\')) = log 2', abs(val-math.log(2)) < 1e-6, f'{val:.9f} vs {math.log(2):.9f}')
chk('(2) G8(a\',b\') = G8(a,b) and G8(a\',b) = G8(a,b\')', abs(G[("a'", "b'")]-G[('a', 'b')]) < 1e-7 and abs(G[("a'", 'b')]-G[('a', "b'")]) < 1e-7,
    f'{G[("a\'", "b\'")]:.10f} {G[("a", "b")]:.10f} {G[("a\'", "b")]:.10f} {G[("a", "b\'")]:.10f}')
print('ALL OK' if ok else 'SOME CHECK FAILED')
