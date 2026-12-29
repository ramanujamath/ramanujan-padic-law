# Proof of (N) at 1/576 (Theorem thm:leg576N): checks for Lemma lem:leg576X and the closing dilogarithm identity.
#  (a) G_m = -1/2 sum_k (-1)^k C(m,k) 4^k/(k^2 C(2k,k))  exactly (m < 15);
#  (b) X(x) == -1/2 sum_{k<=h} x^k (1+x)^(h-k)/k^2 as polynomials over F_p (coefficientwise, p <= 103);
#  (c) the identity 6 q2 q3 - 3 Li(1/3) - 3 Li(-1/3) == RHS(N) as a linear combination of instances of
#      Granville (4), (5), inversion and distribution at arguments +-2^a 3^b; each instance checked numerically.
from fractions import Fraction as Fr
from math import comb
import sympy

def G_exact(m):
    O = Fr(0); g = Fr(0)
    for l in range(1, m+1): O += Fr(1, 2*l-1); g += O/l
    return g
def G_binom(m):
    return -Fr(1, 2)*sum(Fr((-1)**k*comb(m, k)*4**k, k*k*comb(2*k, k)) for k in range(1, m+1))

def X_poly_check(p):
    inv = lambda a: pow(a % p, -1, p); h = (p-1)//2
    O = [0]*(h+1)
    for n in range(1, h+1): O[n] = (O[n-1]+inv(2*n-1)) % p
    G = [0]*(h+1)
    for m in range(1, h+1): G[m] = (G[m-1]+O[m]*inv(m)) % p
    lhs = [comb(h, m)*G[m] % p for m in range(h+1)]
    rhs = [(-inv(2)*sum(comb(h-k, m-k)*inv(k*k) for k in range(1, m+1))) % p for m in range(h+1)]
    return lhs == rhs

def fact23(n):
    s = 1 if n > 0 else -1; n = abs(n); i = j = 0
    while n % 2 == 0: n //= 2; i += 1
    while n % 3 == 0: n //= 3; j += 1
    return (s, i, j) if n == 1 else None
def qlin(n):
    f = fact23(n); return None if f is None else (f[1], f[2])
def qx(x):
    a, b = x.numerator, x.denominator
    if a == b: return None
    qa, qb, qab = qlin(a), qlin(b), qlin(a-b)
    if None in (qa, qb, qab): return None
    return tuple(x*(qa[t]-qb[t])-(x-1)*(qab[t]-qb[t]) for t in range(2))

base = [Fr(*t) for t in [(-2,), (1, 3), (-1, 3), (1, 9), (2, 3), (3,), (1, 2), (-1, 2), (3, 2), (4, 3), (3, 4), (1, 4), (4,), (2,), (-3,),
        (9,), (8, 9), (9, 8), (-8,), (-1, 8), (1, 8), (8,), (-1, 9), (-9,), (4, 9), (9, 4), (-1, 4), (-4,), (-2, 3), (-3, 2), (1, 6), (6,)]]
P = sorted({x for x in base if x not in (0, 1) and fact23(x.numerator) and fact23(x.denominator)})
idx = {x: i for i, x in enumerate(P)}; nv = len(P)+3
names = [f'Li({x})' for x in P]+['q2^2', 'q3^2', 'q2q3']

def relations():
    rels = []
    def G(x, c, v):
        if x in (0, 1, -1): return True
        if x not in idx: return False
        v[idx[x]] += c; return True
    for x in P:
        for kind in ('G4', 'inv', 'dist', 'G5'):
            v = [Fr(0)]*nv
            if kind == 'G4': good = G(x, 1, v) and G(1-x, -1, v) and G(1-1/x, -x, v)
            elif kind == 'inv': good = G(1/x, 1, v) and G(x, -1/x, v)
            elif kind == 'dist': good = G(x*x, 1, v) and G(x, -2*(1+x), v) and G(-x, -2*(1-x), v)
            else:
                qv = qx(x); good = qv is not None and G(x, 2*x, v) and G(1-x, 2*(1-x), v)
                if good: a, b = qv; v[-3] += a*a; v[-2] += b*b; v[-1] += 2*a*b
            if good: rels.append((kind, x, v))
    return rels

def numcheck(v, p):
    inv = lambda a: pow(a % p, -1, p)
    L2 = lambda t: sum(pow(t, k, p)*inv(k*k) for k in range(1, p)) % p
    fq = lambda a: ((pow(a, p-1, p*p)-1)//p) % p
    vals = [L2(x.numerator*inv(x.denominator)) for x in P]+[fq(2)**2, fq(3)**2, fq(2)*fq(3)]
    return sum((c.numerator*inv(c.denominator) % p)*w for c, w in zip(v, vals)) % p

if __name__ == '__main__':
    print('(a) G_m identity exact for m<15:', all(G_exact(m) == G_binom(m) for m in range(15)))
    print('(b) X polynomial congruence, all p in [7,103]:', all(X_poly_check(p) for p in sympy.primerange(7, 104)))
    rels = relations()
    print(f'(c) {len(rels)} relation instances; numerically valid at p in 13,17,23,101,211:',
          all(numcheck(v, p) == 0 for _, _, v in rels for p in (13, 17, 23, 101, 211)))
    # T = (6q2q3 - 3Li(1/3) - 3Li(-1/3)) - (2q2^2+2q3^2-2Li(-2)+2Li(1/3)-Li(1/9))
    T = [Fr(0)]*nv
    for x, c in [(Fr(1, 3), -5), (Fr(-1, 3), -3), (Fr(-2), 2), (Fr(1, 9), 1)]: T[idx[x]] += c
    T[-3] += -2; T[-2] += -2; T[-1] += 6
    A = sympy.Matrix([[sympy.Rational(c.numerator, c.denominator) for c in v] for _, _, v in rels]).T
    b = sympy.Matrix([sympy.Rational(c.numerator, c.denominator) for c in T])
    sol, params = A.gauss_jordan_solve(b); sol = sol.subs({t: 0 for t in params})
    print('    T = sum of:')
    for (kind, x, _), c in zip(rels, sol):
        if c != 0: print(f'      {c} * [{kind} at x={x}]')
    print('    T numerically 0 at p in 13,17,23,101,211:', all(numcheck(T, p) == 0 for p in (13, 17, 23, 101, 211)))
