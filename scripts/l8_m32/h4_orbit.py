"""Which of P1, sigma P1, P2, sigma P2 (lem:L8archinput) is the pair X = (tau3/2, (taue+1)/2)?
Search the normalizer of Gamma_0(4) for n with (h4(n z1), h4(n z2)) equal to the h4-values of a known pair."""
from mpmath import mp, mpf, sqrt, exp, pi, nstr, matrix
mp.dps = 40
N = 200
def eta_prod(q, m, e):
    p = mpf(1)
    for n in range(1, N):
        p *= (1 - q ** (m * n))
    return p ** e
def h4(t):
    q = exp(2j * pi * t)
    return eta_prod(q, 1, 8) / eta_prod(q, 4, 8) / q
def red(z):  # move to large Im via SL2(Z)-steps that keep Gamma_0(4)-class? no: only use for evaluation convergence
    return z
t3 = 1j * sqrt(mpf(3) / 2); te = 1j / sqrt(mpf(2))
mob = lambda M, z: (M[0] * z + M[1]) / (M[2] * z + M[3])
# normalizer generators (as real matrices up to scalar): W4 = [0,-1,4,0], S = [1,1/2,0,1]
import itertools
W4 = (0, -1, 4, 0); S = (1, mpf(1) / 2, 0, 1); I = (1, 0, 0, 1)
def comp(A, B):
    a, b, c, d = A; e, f, g, h = B
    return (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)
words = {'1': I}
frontier = dict(words)
for _ in range(6):
    new = {}
    for w, M in frontier.items():
        for name, G in (('W4', W4), ('S', S)):
            new[w + '.' + name] = comp(G, M)
    words.update(new); frontier = new
def hval(z):
    # bring z up by Gamma_0(4)-invariant means: h4 is Gamma_0(4)-invariant; just evaluate if Im large enough
    from mpmath import mpc
    best = z
    for c in range(4, 60, 4):
        for d in range(-80, 81):
            from math import gcd
            if gcd(c, d) != 1: continue
            v = z.imag / abs(c * z + d) ** 2
            if v > best.imag * (1 + mpf(10) ** -20):
                # find a,b with ad - bc = 1
                def eg(a, b):
                    if b == 0: return (a, 1, 0)
                    g, x, y = eg(b, a % b); return (g, y, x - (a // b) * y)
                g, x, y = eg(d, c)
                best = (x * z - y) / (c * z + d)
    return h4(best)
pairs = {'P1': (t3, te), 'sigma P1': (-1 / (2 * t3), te / (2 * te + 1)), 'P2': (t3 / 2, te / 2), 'sigma P2': (-1 / (4 * t3), (te + 1) / 2)}
ref = {k: (hval(a), hval(b)) for k, (a, b) in pairs.items()}
for k, v in ref.items(): print(k, nstr(v[0].real, 15), nstr(v[1].real, 15))
X = (t3 / 2, (te + 1) / 2)
print('X  ', nstr(hval(X[0]).real, 15), nstr(hval(X[1]).real, 15))
found = set()
for w, M in words.items():
    hv = (hval(mob(M, X[0])), hval(mob(M, X[1])))
    for k, v in ref.items():
        if abs(hv[0] - v[0]) + abs(hv[1] - v[1]) < mpf(10) ** -20 and k not in found:
            found.add(k); print('X ~', k, 'via n =', w)
    # also swapped coordinates are not allowed (different discriminants)
