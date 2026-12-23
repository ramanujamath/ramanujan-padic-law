"""Round 9 of the conj:P3 work (sec/cycles.tex, lem:P3loc23, thm:P3archEisall, obs:P3twoEis): the identity of
prop:P3archEis for every f prime to 6.

Write lambda = f/2 + (y/den) sqrt(d_F) (den = 6, d_F = 3 for -1/12; den = 12, d_F = 6 for 1/100), so that
nu = y + f sqrt(d_F) has N(nu) = -m with m = (3|D| f^2 - 4y^2)/4 the Gross-Zagier argument m(x), x = 2y.
Modes:
  local P E A K z     local Whittaker polynomials sum_k c_k X^k at P in {2,3} for every class (f mod P^A, y mod P^A),
                      lattice taken mod P^E, levels k <= K; prints the distinct polynomials by y mod P
  hensel P E J A z    for every class and every v in L_P mod P^E with ord_v(Q_alpha(v) - lambda) >= J - dord, the second
                      elementary divisor exponent u2 of the Z_P-module B_alpha(v, L_P) (coordinates A + B sqrt d_F)
  perx z f1 f2 ...    term-by-term (in x) check of S_z(D f^2) = c_z sum_{g | f} mu(g) chi_F(g) g S_z(f/g), c = 36, 72
  two z n1 n2 ...     the Diff-at-2 part of S_z(n) against a_n(6.4.a.a) = coefficients of (eta(t)eta(2t)eta(3t)eta(6t))^2
  collect             write data/anomalous/p3_gz_eisenstein_allf.json from the *.out files in the current directory
Uses scripts/p3_gz_eisenstein.py (Local, whittaker_coeffs, Book) and scripts/p3_gz_closed.py.
"""
import sys, os, json, itertools, runpy
from fractions import Fraction as Fr
import numpy as np
from sympy import factorint, divisors
HERE = os.path.dirname(os.path.abspath(__file__))
E = runpy.run_path(os.path.join(HERE, 'p3_gz_eisenstein.py'))
GC = E['GC']; Book = E['Book']; wc = E['whittaker_coeffs']; hil = E['hil']; ordv_split = E['ordv_split']; ordp = E['ordp']
DEN = {'-1/12': 6, '1/100': 12}
CZ = {'-1/12': 36, '1/100': 72}

def local(P, e, a, K, z):
    bk = Book(z, e2=(e if P == 2 else 3), e3=(e if P == 3 else 2)); L = bk.L2 if P == 2 else bk.L3
    res = {}
    for f0 in range(1, P**a):
        if f0 % P == 0: continue
        f = f0
        while f % 2 == 0 or f % 3 == 0: f += P**a
        for y0 in range(P**a):
            c = wc(L, Fr(f, 2), Fr(y0, DEN[z]), K)
            res.setdefault((y0 % P, tuple(str(t) for t in c)), 0)
            res[(y0 % P, tuple(str(t) for t in c))] += 1
    return [{'y_mod_p': r, 'coeffs': list(k), 'classes': n} for (r, k), n in sorted(res.items())]

def hensel(P, e, j0, a, z):
    A_, B_, C_ = E['SER'][z]['form']; d = E['SER'][z]['DF']
    S1 = np.array([[B_, 2*C_], [-2*A_, -B_]], dtype=object); S2 = np.array([[-3, 2], [-6, 3]], dtype=object)
    bk = Book(z, e2=3, e3=2); CC = bk.L2.CC
    det = lambda x: x[0][0]*x[1][1] - x[0][1]*x[1][0]
    mat = lambda v: np.array([[v[0], v[1]], [6*v[2], v[3]]], dtype=object)
    Bd = lambda x, y: det(x+y) - det(x) - det(y)
    J = lambda x: S1.dot(x).dot(S2)
    Qa = lambda v: (Fr(det(mat(v)), 2), Fr(Bd(J(mat(v)), mat(v)), 4*d*CC))
    Ba = lambda v, w: (Fr(Bd(mat(v), mat(w)), 2), Fr(Bd(J(mat(v)), mat(w)) + Bd(J(mat(w)), mat(v)), 4*d*CC))
    def op(q):
        q = Fr(q)
        if q == 0: return 10**6
        n, dd, k = q.numerator, q.denominator, 0
        while n % P == 0: n //= P; k += 1
        while dd % P == 0: dd //= P; k -= 1
        return k
    ordv = lambda A, B: op(A*A - d*B*B)
    dord = op(d if d % 4 == 1 else 4*d)
    basis = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    worst = -10**6; nsol = 0
    for f0 in range(1, P**a):
        if f0 % P == 0: continue
        f = f0
        while f % 2 == 0 or f % 3 == 0: f += P**a
        for y0 in range(P**a):
            l0, l1 = Fr(f, 2), Fr(y0, DEN[z])
            for v in itertools.product(range(P**e), repeat=4):
                QA, QB = Qa(v)
                if ordv(QA - l0, QB - l1) < j0 - dord: continue
                nsol += 1
                G = [Ba(v, w) for w in basis]
                u1 = min(min(op(g[0]), op(g[1])) for g in G)
                m2 = min(op(G[i][0]*G[k][1] - G[i][1]*G[k][0]) for i in range(4) for k in range(i+1, 4))
                worst = max(worst, m2 - u1)
    sQ = min(min(ordv(*Qa(w)) for w in basis), min(ordv(*Ba(w1, w2)) for w1 in basis for w2 in basis))
    return {'solutions': nsol, 'max_u2': worst, 'min_ordv_on_basis': sQ, 'dord': dord}

def term(bk, t0, b):
    """weighted contribution {l: w_lambda * tildeW_lambda} of lambda = t0 + b sqrt(d_F) (factor b not included)"""
    DF = bk.DF
    if DF*b*b >= t0*t0: return {}
    c2 = wc(bk.L2, t0, b, 10)
    if not any(c2): return {}
    c3 = wc(bk.L3, t0, b, 6)
    if not any(c3): return {}
    W2, W3 = sum(c2), sum(c3); d2 = -sum(i*c for i, c in enumerate(c2)); d3 = -sum(i*c for i, c in enumerate(c3))
    Nl = t0*t0 - DF*b*b; x = Nl/bk.Na; diff = []
    if hil(x, -3, 2) == -1: diff.append((2, None))
    if hil(x, -3, 3) == -1: diff.append((3, None))
    rho = Fr(1)
    for l in sorted((set(factorint(abs(Nl.numerator))) | set(factorint(abs(bk.Na.numerator)))) - {2, 3}):
        if pow(DF % l, (l-1)//2, l) == 1:
            for sg in (1, -1):
                kl = ordv_split(t0, b, l, sg, DF); ka = ordv_split(bk.a0, bk.a1, l, sg, DF)
                if pow((-3) % l, (l-1)//2, l) == 1: rho *= kl + 1
                elif (kl - ka) % 2: diff.append((l, kl))
                elif kl % 2: rho *= 0
        else:
            rho *= ordp(Nl.numerator, l)//2 + 1
    if len(diff) != 1 or rho == 0: return {}
    p0, k0 = diff[0]
    f2 = d2 if p0 == 2 else W2; f3 = d3 if p0 == 3 else W3
    other = Fr(k0+1, 2) if p0 not in (2, 3) else 1
    return {p0: (Fr(1, 2) if p0 == 2 else 1)*f2*f3*other*rho}

def mu(g): f = factorint(g); return 0 if any(e > 1 for e in f.values()) else (-1)**len(f)
def chiF(z, g):
    """quadratic character of F = Q(sqrt3), Q(sqrt6) (discriminant 12, 24); equals (P(z)/g) for g prime to 30"""
    from sympy import jacobi_symbol
    c = 1
    for q, e in factorint(g).items(): c *= int(jacobi_symbol((12 if z == '-1/12' else 24) % q, q))**e
    return c
def chi3(n): return 0 if n % 3 == 0 else (1 if n % 3 == 1 else -1)

def perx(z, f):
    bk = Book(z); den, cz = DEN[z], CZ[z]; D = GC['SER'][z]['D']; d = D*f*f; N = 3*abs(d); bad = []; nx = 0
    x = 2
    while x*x < N:
        m = (N - x*x)//4; Lh = {}
        if chi3(x//2):
            for l in factorint(m):
                c = GC['c_l'](m, l, d)
                if c: Lh[l] = chi3(x//2)*x*c
        R = {}
        for g in divisors(f):
            k = mu(g)*chiF(z, g)
            if not k: continue
            for s in (1, -1):
                b = Fr(s*x, 2*den*g)
                if (b*48).denominator != 1: continue
                for l, v in term(bk, Fr(f, 2*g), b).items(): R[l] = R.get(l, 0) + cz*k*g*b*v
        R = {l: v for l, v in R.items() if v}
        if Lh != R: bad.append(x)
        nx += 1; x += 2
    return {'z': z, 'f': f, 'x_values': nx, 'mismatches': bad}

def a6(nmax):
    c = [0]*(nmax+1); c[1] = 1
    for k in (1, 2, 3, 6):
        for n in range(1, nmax//k + 1):
            for _ in range(2):
                for i in range(nmax, k*n - 1, -1): c[i] -= c[i - k*n]
    return c

def two(z, ns):
    bk = Book(z); den = DEN[z]; a = a6(max(ns)); out = []
    for n in ns:
        t0 = Fr(n, 2); tot = Fr(0); K = int(n*bk.DF**0.5*den/2) + 1
        for k in range(-K, K+1):
            b = Fr(k, den); tot += b*term(bk, t0, b).get(2, 0)
        out.append({'n': n, 'diff2_part': str(tot), 'a_n': a[n], 'ratio': str(tot/a[n]) if a[n] else None})
    return out

if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'local':
        P, e, a, K = map(int, sys.argv[2:6]); z = sys.argv[6]
        print(json.dumps({'mode': 'local', 'z': z, 'p': P, 'e': e, 'a': a, 'K': K, 'polys': local(P, e, a, K, z)}))
    elif mode == 'hensel':
        P, e, j0, a = map(int, sys.argv[2:6]); z = sys.argv[6]
        print(json.dumps(dict(mode='hensel', z=z, p=P, e=e, j0=j0, a=a, **hensel(P, e, j0, a, z))))
    elif mode == 'perx':
        z = sys.argv[2]
        for f in map(int, sys.argv[3:]): print(json.dumps(dict(mode='perx', **perx(z, f))), flush=True)
    elif mode == 'two':
        z = sys.argv[2]; print(json.dumps({'mode': 'two', 'z': z, 'rows': two(z, list(map(int, sys.argv[3:])))}))
    elif mode == 'collect':
        rows = []
        for fn in sorted(os.listdir('.')):
            if fn.endswith('.out'):
                rows += [json.loads(l) for l in open(fn) if l.strip().startswith('{')]
        json.dump({'description': __doc__.strip().split('\n')[0] + ' Outputs of the modes local, hensel, perx, two.',
                   'rows': rows}, open(os.path.join(HERE, '..', 'data', 'anomalous', 'p3_gz_eisenstein_allf.json'), 'w'), indent=1)
