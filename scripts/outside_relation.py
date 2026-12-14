"""Exact search for modular relations P(x, w) = 0 between the mirror maps of two Apery-like families,
q_X(x) = s1 q_G(s2 w)^k, with bidegrees given on the command line.  Pure-Fraction linear algebra.
usage: python3 outside_relation.py X G k s1 s2 dx dw [M]"""
import sys, os, json
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from h1_frobenius_az import r_az
FAM = {'Franel4': (6, 2, -64, 4), 'Cooper7': (13, 4, -27, 3), 'AZ14': (14, 6, 192, -12),
       'Apery': (17, 5, 1, 0), 'Domb': (10, 4, 64, 0), 'AZ12': (12, 4, 16, 0), 'AZ9': (9, 3, -27, 0),
       'AZ16': (16, 8, 256, 0), 'AZ7': (7, 3, 81, 0), 'AZ11': (11, 5, 125, 0),
       'hyp2': (32, 8, 0, 0), 'hyp3': (54, 12, 0, 0), 'hyp4': (128, 24, 0, 0), 'hyp6': (864, 120, 0, 0)}
CF = {'6A': (7, 2, -8), '10_3_9': (10, 3, 9), 'L5': (11, 3, -1), 'L8': (12, 4, 32), '17_6_72': (17, 6, 72),
      'L9': (9, 3, 27), 'Leg32': (32, 12, 256), 'Leg54': (54, 21, 729)}
for n, (a, b, c) in CF.items(): FAM[n] = (2 * a, 2 * b, 16 * c, -4 * c)

def series_tools(M):
    def mul(A, B): return [sum(A[i] * B[j - i] for i in range(j + 1)) for j in range(M)]
    def inv(A):
        R = [Fr(0)] * M; R[0] = Fr(1) / A[0]
        for n in range(1, M): R[n] = -sum(A[i] * R[n - i] for i in range(1, n + 1)) / A[0]
        return R
    def expser(Lg):
        E = [Fr(0)] * M; E[0] = Fr(1)
        for n in range(1, M): E[n] = sum(k * Lg[k] * E[n - k] for k in range(1, n + 1)) / n
        return E
    def compose(A, B):
        out = [Fr(0)] * M
        for k in range(M - 1, -1, -1):
            out = mul(out, B); out[0] += A[k]
        return out
    def revert(A):
        # Lagrange-free: iterate R <- (x - (A(R) - a1 R))/a1, gains one order per step
        a1 = A[1]; Rv = [Fr(0), 1 / a1] + [Fr(0)] * (M - 2)
        for _ in range(M):
            AR = compose(A, Rv)
            new = [((1 if n == 1 else 0) - (AR[n] - a1 * Rv[n])) / a1 for n in range(M)]
            if new == Rv: break
            Rv = new
        return Rv
    return mul, inv, expser, compose, revert

def mirror(name, M):
    mul, inv, expser, compose, revert = series_tools(M)
    r = r_az(*FAM[name], M, 2)
    F0 = [r[n][0] for n in range(M)]; F1 = [r[n][1] for n in range(M)]
    return [Fr(0)] + expser(mul(F1, inv(F0)))[:M - 1], F0

def nullspace(rows, ncols):
    """rows: list of lists of Fractions. Returns one nonzero kernel vector or None (Gauss-Jordan)."""
    A = [r[:] for r in rows]; piv = []; r = 0
    for c in range(ncols):
        p = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if p is None: continue
        A[r], A[p] = A[p], A[r]
        iv = 1 / A[r][c]; A[r] = [v * iv for v in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                f = A[i][c]; A[i] = [a - f * b for a, b in zip(A[i], A[r])]
        piv.append(c); r += 1
        if r == len(A): break
    free = [c for c in range(ncols) if c not in piv]
    if not free: return None
    f = free[0]; v = [Fr(0)] * ncols; v[f] = Fr(1)
    for i, c in enumerate(piv): v[c] = -A[i][f]
    return v

def relation(X, G, k, s1, s2, dx, dw, M):
    mul, inv, expser, compose, revert = series_tools(M)
    qx, Fx = mirror(X, M); qw, Fw = mirror(G, M)
    qws = [c * s2 ** n for n, c in enumerate(qw)]
    T = [Fr(1)] + [Fr(0)] * (M - 1)
    for _ in range(k): T = mul(T, qws)
    T = [s1 * c for c in T]
    xw = compose(revert(qx), T)
    cols = []; xp = [Fr(1)] + [Fr(0)] * (M - 1)
    for i in range(dx + 1):
        for j in range(dw + 1):
            cols.append([Fr(0)] * j + xp[:M - j])
        xp = mul(xp, xw)
    rows = [[c[n] for c in cols] for n in range(M)]
    v = nullspace(rows, len(cols))
    return v, xw, Fx, Fw

if __name__ == '__main__':
    X, G = sys.argv[1], sys.argv[2]; k, s1, s2, dx, dw = map(int, sys.argv[3:8])
    M = int(sys.argv[8]) if len(sys.argv) > 8 else (dx + 1) * (dw + 1) + 12
    v, xw, Fx, Fw = relation(X, G, k, s1, s2, dx, dw, M)
    if v is None: print(X, G, k, s1, s2, (dx, dw), 'none'); sys.exit()
    import sympy
    from math import lcm
    L = 1
    for c in v: L = lcm(L, c.denominator)
    x, w = sympy.symbols('x w')
    P = sum(int(v[i * (dw + 1) + j] * L) * x ** i * w ** j for i in range(dx + 1) for j in range(dw + 1))
    print(X, G, k, s1, s2, (dx, dw), 'M', M, sympy.factor(P))
