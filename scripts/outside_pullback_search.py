"""Search for mirror-map relations between the three non-C anomalous families
(Franel^4 = AZ(6,2,-64,4), Cooper 7 = AZ(13,4,-27,3), AZ(14,6,192,-12)) and
good families (d = 0 Apery-like, hypergeometric) and the C-families.
For each pair: q_X(x) = s1 * q_G(s2 w)^k  (k = 1, 2, 3), then look for P(x, w) = 0 of small bidegree.
Output: data/anomalous/outside/pullback_search.json."""
import sys, os, json
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy
import h1_frobenius as H
from h1_frobenius_az import r_az
M = int(os.environ.get('M', 30))
def mul(A, B): return [sum(A[i] * B[j - i] for i in range(j + 1)) for j in range(M)]
def inv(A):
    R = [Fr(0)] * M; R[0] = Fr(1) / A[0]
    for n in range(1, M): R[n] = -sum(A[i] * R[n - i] for i in range(1, n + 1)) / A[0]
    return R
def expser(Lg):
    E = [Fr(0)] * M; E[0] = Fr(1)
    for n in range(1, M): E[n] = sum(k * Lg[k] * E[n - k] for k in range(1, n + 1)) / n
    return E
def mirror(r):
    F0 = [r[n][0] for n in range(M)]; F1 = [r[n][1] for n in range(M)]
    return [Fr(0)] + expser(mul(F1, inv(F0)))[:M - 1], F0
def compose(A, B):
    out = [Fr(0)] * M
    for k in range(M - 1, -1, -1):
        out = mul(out, B); out[0] += A[k]
    return out
def revert(A):
    a1 = A[1]; Rv = [Fr(0), 1 / a1] + [Fr(0)] * (M - 2)
    for _ in range(M):
        AR = compose(A, Rv)
        new = [((1 if n == 1 else 0) - (AR[n] - a1 * Rv[n])) / a1 for n in range(M)]
        if new == Rv: break
        Rv = new
    return Rv
BIDEG = [(1, 1), (1, 2), (2, 1), (1, 3), (3, 1), (2, 2), (1, 4), (4, 1), (2, 3), (3, 2), (2, 4), (4, 2), (3, 3), (1, 6), (6, 1), (2, 6), (6, 2)]
def relation(xw):
    for dx, dw in BIDEG:
        if (dx + 1) * (dw + 1) > M - 4: continue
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
            return sympy.factor(P), (dx, dw)
    return None, None
OUT = {'Franel4': (6, 2, -64, 4), 'Cooper7': (13, 4, -27, 3), 'AZ(14,6,192,-12)': (14, 6, 192, -12)}
GOOD = {'Apery': (17, 5, 1, 0), 'Domb': (10, 4, 64, 0), 'AZ(12,4,16,0)': (12, 4, 16, 0), 'AZ(9,3,-27,0)': (9, 3, -27, 0),
        'AZ(16,8,256,0)': (16, 8, 256, 0), 'AZ(7,3,81,0)': (7, 3, 81, 0), 'AZ(11,5,125,0)': (11, 5, 125, 0),
        'hyp s=1/2': (32, 8, 0, 0), 'hyp s=1/3': (54, 12, 0, 0), 'hyp s=1/4': (128, 24, 0, 0), 'hyp s=1/6': (864, 120, 0, 0)}
CF = {'6A': (7, 2, -8), '(10,3,9)': (10, 3, 9), 'L5': (11, 3, -1), 'L8': (12, 4, 32), '(17,6,72)': (17, 6, 72),
      'L9': (9, 3, 27), 'Leg32': (32, 12, 256), 'Leg54': (54, 21, 729)}
for n, (a, b, c) in CF.items(): GOOD['C:' + n] = (2 * a, 2 * b, 16 * c, -4 * c)
for n, v in OUT.items(): GOOD['O:' + n] = v
only = sys.argv[1:] or list(OUT)
mir = {n: mirror(r_az(*v, M, 2)) for n, v in GOOD.items()}
found = {}
for xn in only:
    qx, Fx = mir['O:' + xn]; qxr = revert(qx)
    for gn, (qw, Fw) in mir.items():
        if gn == 'O:' + xn: continue
        for k in (1, 2, 3):
            hit = False
            for s1 in (1, -1):
                for s2 in (1, -1):
                    qws = [c * s2 ** n for n, c in enumerate(qw)]
                    T = [Fr(1)] + [Fr(0)] * (M - 1)
                    for _ in range(k): T = mul(T, qws)
                    T = [s1 * c for c in T]
                    xw = compose(qxr, T)
                    P, bd = relation(xw)
                    if P is None: continue
                    Fxw = [Fr(0)] * M; Xp = [Fr(1)] + [Fr(0)] * (M - 1)
                    for n in range(M): Fxw = [f + Fx[n] * x for f, x in zip(Fxw, Xp)]; Xp = mul(Xp, xw)
                    mult = mul(Fxw, inv([c * s2 ** n for n, c in enumerate(Fw)]))
                    rec = dict(good=gn, k=k, s1=s1, s2=s2, bideg=bd, relation=str(P), x_of_w=[str(c) for c in xw[:10]],
                               multiplier=[str(c) for c in mult[:12]])
                    found.setdefault(xn, []).append(rec)
                    print(xn, '<-', gn, rec, flush=True); hit = True; break
                if hit: break
os.makedirs('data/anomalous/outside', exist_ok=True)
json.dump(found, open('data/anomalous/outside/pullback_search_%s.json' % '_'.join(o.replace('(', '').replace(')', '').replace(',', '-') for o in only), 'w'), indent=1)
