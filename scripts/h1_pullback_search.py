"""For each anomalous C-family (x) and each good d=0 Apery-like family (w), search for an algebraic relation P(x,w)=0
with q_x(x) = (+-) q_w(+-w)^k (mirror maps), and report the multiplier F_x(x(w)) / F_w(w)."""
import sys, os, json
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy
import h1_frobenius as H
from h1_frobenius_az import r_az
M = 26
def mul(A, B): return [sum(A[i] * B[j - i] for i in range(j + 1)) for j in range(M)]
def inv(A):
    R = [Fr(0)] * M; R[0] = Fr(1) / A[0]
    for n in range(1, M): R[n] = -sum(A[i] * R[n - i] for i in range(1, n + 1)) / A[0]
    return R
def expser(L):
    E = [Fr(0)] * M; E[0] = Fr(1)
    for n in range(1, M): E[n] = sum(k * L[k] * E[n - k] for k in range(1, n + 1)) / n
    return E
def mirror(r):
    F0 = [r[n][0] for n in range(M)]; F1 = [r[n][1] for n in range(M)]
    return [Fr(0)] + expser(mul(F1, inv(F0)))[:M - 1], F0
def compose(A, B):
    # Horner: A(B) = a0 + B(a1 + B(a2 + ...))
    out = [Fr(0)] * M
    for k in range(M - 1, -1, -1):
        out = mul(out, B); out[0] += A[k]
    return out
def revert(A):
    # Newton iteration-free: Lagrange via successive substitution with doubling of precision is overkill; use
    # fixed-point R = (x - (A(R) - A1 R)) / A1, each step gains one order
    a1 = A[1]; Rv = [Fr(0), 1 / a1] + [Fr(0)] * (M - 2)
    for _ in range(M):
        AR = compose(A, Rv)
        new = [Fr(0)] * M
        for n in range(M): new[n] = ((1 if n == 1 else 0) - (AR[n] - a1 * Rv[n])) / a1
        if new == Rv: break
        Rv = new
    return Rv
def relation(xw):   # xw = x as a series in w; find P(x,w)=0 of small bidegree
    for dx, dw in [(1, 1), (1, 2), (2, 1), (1, 3), (2, 2), (1, 4), (2, 3), (3, 2), (2, 4), (3, 3)]:
        cols = []; xp = [Fr(1)] + [Fr(0)] * (M - 1)
        for i in range(dx + 1):
            for j in range(dw + 1):
                cols.append([Fr(0)] * j + xp[:M - j])
            xp = mul(xp, xw)
        Mx = sympy.Matrix([[sympy.Rational(c[n].numerator, c[n].denominator) for c in cols] for n in range(M)])
        ns = Mx.nullspace()
        if ns:
            v = ns[0]; v = v * sympy.lcm([x.q for x in v])
            X, Wv = sympy.symbols('x w')
            P = sum(v[i * (dw + 1) + j] * X ** i * Wv ** j for i in range(dx + 1) for j in range(dw + 1))
            return sympy.factor(P)
    return None
CF = {'6A': (7, 2, -8), '(10,3,9)': (10, 3, 9), 'L5': (11, 3, -1), 'L8': (12, 4, 32), '(17,6,72)': (17, 6, 72),
      'L9': (9, 3, 27), 'Leg32': (32, 12, 256), 'Leg54': (54, 21, 729)}
GOOD = {'Apery': (17, 5, 1, 0), 'Domb': (10, 4, 64, 0), 'AZ(12,4,16,0)': (12, 4, 16, 0), 'AZ(9,3,-27,0)': (9, 3, -27, 0),
        'AZ(16,8,256,0)': (16, 8, 256, 0), 'AZ(7,3,81,0)': (7, 3, 81, 0), 'AZ(11,5,125,0)': (11, 5, 125, 0)}
qx_all = {n: mirror(H.r_coeffs(*abc, M, 2)) for n, abc in CF.items()}
qx_rev = {n: revert(v[0]) for n, v in qx_all.items()}
print('reverted', flush=True)
qw_all = {}
for n, abcd in GOOD.items():
    try: qw_all[n] = mirror(r_az(*abcd, M, 2))
    except Exception as e: print('skip', n, e)
found = {}
for cn, (qx, Fx) in qx_all.items():
    for gn, (qw, Fw) in qw_all.items():
        for k in (1, 2):
            for s1 in (1, -1):
                for s2 in (1, -1):
                    # q_x(x) = s1 * q_w(s2 w)^k   ->  x = q_x^{-1}( s1 q_w(s2 w)^k )
                    qws = [c * s2 ** n for n, c in enumerate(qw)]
                    T = [Fr(1)] + [Fr(0)] * (M - 1)
                    for _ in range(k): T = mul(T, qws)
                    T = [s1 * c for c in T]
                    try: xw = compose(qx_rev[cn], T)
                    except ZeroDivisionError: continue
                    P = relation(xw)
                    if P is not None:
                        # multiplier F_x(x(w)) / F_w(s2 w)
                        Fxw = [Fr(0)] * M; Xp = [Fr(1)] + [Fr(0)] * (M - 1)
                        for n in range(M): Fxw = [f + Fx[n] * x for f, x in zip(Fxw, Xp)]; Xp = mul(Xp, xw)
                        Fws = [c * s2 ** n for n, c in enumerate(Fw)]
                        mult = mul(Fxw, inv(Fws))
                        found.setdefault(cn, []).append((gn, k, s1, s2, str(P), [str(c) for c in mult[:8]]))
                        print(cn, '<-', gn, 'k', k, 's1', s1, 's2', s2, 'relation', P, 'multiplier', [str(c) for c in mult[:8]], flush=True)
                        break
                else: continue
                break
json.dump(found, open(os.path.join(H.__file__.rsplit('/', 2)[0], 'data', 'anomalous', 'pullbacks.json'), 'w'), indent=1)
