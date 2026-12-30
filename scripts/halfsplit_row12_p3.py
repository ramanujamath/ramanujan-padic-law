"""Row 12 (sum (8k+1) a_k 9^-k, chi = chi_{-3}): proof of the p^3 digit of the lower half (wave 6, task 2).

T == (1/3)(2^(1-p) - 1 - (p/2) B1 + (p^2/4) B2) (mod p^3)  [prop:halfsplitWZ12p2].  This script certifies
  (i)   B1 == 10 q2 - 9 q3 + p B1' (mod p^2) with B1' given by finite dilogarithms (second digit of B1),
  (ii)  B2 (mod p) in the same terms,
  (iii) 15 chi L(3-p,chi_-3) == 4q2^2 - 12q2q3 + 3q3^2 - 4Li2(-2) - 2Li2(-3) + 2Y (mod p),
and checks S_lo == chi p + (1/4) p^3 L(3-p,chi) (mod p^4) prime by prime.

Ingredients (all proved in the paper, prop:row12p3 and lem:row12FE):
  * exact binomial-harmonic closed forms (Pascal recurrence) for the five pieces of B2      -> part A
  * the two-variable congruence for general y, and the finite five-term relation (5T) it gives
    with the stuffle; inversion; Granville's (4)                                             -> part B
  * exact Q(sqrt-3)-linear certificates: target = sum c_i (relation instance i), for
    p == 1 and p == 2 (mod 3) separately                                                     -> part C
  * per-prime checks 5 <= p < PMAX                                                           -> part D
Usage: python3 scripts/halfsplit_row12_p3.py [PMAX=400]   output: data/anomalous/outside/halfsplit_row12_p3.txt
Pure Python (fractions); runs in a few minutes.
"""
import sys, random, math
from fractions import Fraction as Fr
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
OUT = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def primes(a, b): return [p for p in range(max(a, 2), b) if all(p % d for d in range(2, int(p ** .5) + 1))]

# ---------------- Q(w), w = sqrt(-3) ----------------
class K:
    __slots__ = ('a', 'b')
    def __init__(s, a=0, b=0): s.a = Fr(a); s.b = Fr(b)
    def __add__(s, o): o = o if isinstance(o, K) else K(o); return K(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, K) else K(o); return K(s.a - o.a, s.b - o.b)
    def __rsub__(s, o): return K(o) - s
    def __neg__(s): return K(-s.a, -s.b)
    def __mul__(s, o):
        if not isinstance(o, (K, int, Fr)): return NotImplemented
        o = o if isinstance(o, K) else K(o); return K(s.a * o.a - 3 * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__
    def conj(s): return K(s.a, -s.b)
    def norm(s): return s.a * s.a + 3 * s.b * s.b
    def inv(s): n = s.norm(); return K(s.a / n, -s.b / n)
    def __truediv__(s, o): o = o if isinstance(o, K) else K(o); return s * o.inv()
    def __rtruediv__(s, o): return K(o) / s
    def __eq__(s, o): o = o if isinstance(o, K) else K(o); return s.a == o.a and s.b == o.b
    def __hash__(s): return hash((s.a, s.b))
    def iszero(s): return s.a == 0 and s.b == 0
    def __pow__(s, n):
        if n < 0: return s.inv() ** (-n)
        r = K(1)
        for _ in range(n): r = r * s
        return r
    def __repr__(s): return str(s.a) if s.b == 0 else f"({s.a}{'+' if s.b >= 0 else ''}{s.b}w)"
W = K(0, 1); Z6 = K(Fr(1, 2), Fr(1, 2)); Z3 = Z6 * Z6

# ---------------- R = (Z/M)[w], w^2 = -3 (= F_p x F_p or F_{p^2} when M = p) ----------------
class R:
    M = None
    def __init__(s, a, b=0): s.a = a % R.M; s.b = b % R.M
    def __add__(s, o): o = o if isinstance(o, R) else R(o); return R(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, R) else R(o); return R(s.a - o.a, s.b - o.b)
    def __rsub__(s, o): return R(o) - s
    def __neg__(s): return R(-s.a, -s.b)
    def __mul__(s, o): o = o if isinstance(o, R) else R(o); return R(s.a * o.a - 3 * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__
    def __pow__(s, n):
        r = R(1); b = s
        while n:
            if n & 1: r = r * b
            b = b * b; n >>= 1
        return r
    def inv(s): n = (s.a * s.a + 3 * s.b * s.b) % R.M; ni = pow(n, -1, R.M); return R(s.a * ni, -s.b * ni)
    def __eq__(s, o): o = o if isinstance(o, R) else R(o); return s.a == o.a and s.b == o.b
    def __repr__(s): return f"({s.a}+{s.b}w)"
def fmod(x, M): x = Fr(x); return x.numerator * pow(x.denominator, -1, M) % M
def toR(k): return R(fmod(k.a, R.M), fmod(k.b, R.M))
def Lin(x, p, d):  # finite polylog sum_{k<p} x^k/k^d in R (M = p or p^2)
    s = R(0); t = R(1)
    for k in range(1, p): t = t * x; s = s + t * pow(k ** d, -1, R.M)
    return s

# ================= Part A: exact closed forms =================
def Hs(n, r=1): return sum(Fr(1, k ** r) for k in range(1, n + 1))
def binom(n, k): return math.comb(n, k) if 0 <= k <= n else 0
def eN1(a, n): return sum(Fr(a) ** M / M for M in range(1, n + 1))
def eN2(a, n): return sum(Fr(a) ** M / M ** 2 for M in range(1, n + 1))
def eN11(a, b, n): return sum(Fr(a) ** M / M * eN1(b, M) for M in range(1, n + 1))
def pieces_direct(n, t):
    P1 = sum(binom(n, j) * t ** j * Hs(j - 1, 2) for j in range(1, n + 1))
    P2 = sum(binom(n, j) * t ** j * Hs(j - 1) ** 2 for j in range(1, n + 1))
    P3 = sum(binom(n, j) * t ** j * (Hs(n, 2) - Hs(n - j, 2)) for j in range(1, n + 1))
    P4 = sum(binom(n, j) * t ** j * (Hs(n) - Hs(n - j)) ** 2 for j in range(1, n + 1))
    Psi = sum(binom(n, j) * t ** j * Hs(j - 1) * Hs(n - j) for j in range(1, n + 1))
    return P1, P2, P3, P4, Psi
# The closed forms, written once for a generic "backend" (exact rationals or symbolic mod-p reduction)
def closed_forms(n, t, N1, N2, N11, cst, lin):
    """returns dict of the pieces; N1(a) etc. are the nested sums at n; cst(x) = constant x times 'one';
    lin(c, e) = c*e for a constant c (rational or vector product handled by backend)."""
    s = 1 + t; tau = 1 / t; sig = 1 + tau; r = t / s; one = Fr(1) if not isinstance(t, K) else K(1)
    sn, tn, sgn, Hn, H2n = cst['sn'], cst['tn'], cst['sgn'], cst['Hn'], cst['H2n']
    def P1f(s, sn): return lin(sn, N11(1 / s, s) - N11(1 / s, one)) - (N11(one, s) - N11(one, one))
    def P2f(s, sn):
        return (lin(2 * sn, N11(one, one) - N11(one, 1 / s)) - 2 * (N11(s, one) - N11(s, 1 / s))
                - lin(sn, N11(1 / s, s) - N11(1 / s, one)) + (N11(one, s) - N11(one, one)))
    def V2(s): return N11(one, s) - N11(one, one)                                  # sum C tau^j / j^2
    def V3(s): return (N11(s, one) - N11(s, 1 / s)) - (N11(one, s) - N11(one, one))  # sum C tau^j H_{j-1}/j
    out = {}
    out['P1'] = P1f(s, sn); out['P2'] = P2f(s, sn)
    out['P3'] = cst['mul'](tn, cst['sub'](cst['mul'](H2n, sgn), P1f(sig, sgn) + V2(sig)))
    SHsig = cst['SH'](sig, sgn)        # sum_j C(n,j) tau^j H_j = sig^n (H_n - N1(1/sig))
    out['P4'] = cst['mul'](tn, cst['add'](cst['sub'](cst['mul2'](Hn, Hn, sgn), cst['mul2'](2, Hn, SHsig)), P2f(sig, sgn) + 2 * V3(sig) + V2(sig)))
    out['Psi'] = (lin(sn, 2 * N11(one, one) - N11(one, 1 / s) - N11(1 / s, one) - N11(r, one) - N11(one, r))
                  - (N11(one, s) - 2 * N11(one, one) + N11(s, one) - N11(s, r) - N2(t)))
    return out
def check_partA():
    for n in range(1, 11):
        for t in [Fr(-3, 4), Fr(2, 5), Fr(7, 3), Fr(-5, 2)]:
            d = pieces_direct(n, t)
            cst = dict(sn=(1 + t) ** n, tn=t ** n, sgn=(1 + 1 / t) ** n, Hn=Hs(n), H2n=Hs(n, 2),
                       mul=lambda a, b: a * b, sub=lambda a, b: a - b, add=lambda a, b: a + b, mul2=lambda a, b, c: a * b * c,
                       SH=lambda sg, sgn: sgn * (Hs(n) - eN1(1 / sg, n)))
            c = closed_forms(n, t, lambda a: eN1(a, n), lambda a: eN2(a, n), lambda a, b: eN11(a, b, n), cst, lambda c, e: c * e)
            assert (c['P1'], c['P2'], c['P3'], c['P4'], c['Psi']) == d, (n, t)
    say('A. closed forms of P1, P2, P3, P4, Psi: exact identities for 1<=n<=10, t in {-3/4, 2/5, 7/3, -5/2}: OK')

# ================= Part B: S-units, relations =================
def decomp(x):  # x = Z6^c 2^a W^b ?
    n = x.norm()
    if n == 0: return None
    num, den, a2, b3 = n.numerator, n.denominator, 0, 0
    while num % 4 == 0: num //= 4; a2 += 1
    while den % 4 == 0: den //= 4; a2 -= 1
    while num % 3 == 0: num //= 3; b3 += 1
    while den % 3 == 0: den //= 3; b3 -= 1
    if num != 1 or den != 1: return None
    y = x / (K(2) ** a2 * W ** b3)
    for c in range(6):
        if y == Z6 ** c: return (c, a2, b3)
    return None
ARGS = sorted({x for c in range(6) for a in range(-3, 4) for b in range(-4, 5)
               for x in [Z6 ** c * K(2) ** a * W ** b] if x != K(1) and decomp(1 - x) is not None},
              key=lambda t: (abs(t.a) + abs(t.b) + t.norm(), t.a, t.b))
def frob(x, eps): return x if eps == 1 else x.conj()        # x^p mod p for S-units
def lam(x): c, a, b = decomp(x); return (Fr(a), Fr(b, 2))  # x^p == frob(x)(1 + p(a q2 + b/2 q3)) mod p^2
def add(d, e, c):
    for k, v in e.items(): d[k] = d.get(k, K(0)) + c * v
    return d
def G(x): return {} if (x == K(1) or x.iszero()) else {('G', x): K(1)}
def qprod(u, v): return {('q22',): u[0] * v[0], ('q23',): u[0] * v[1] + u[1] * v[0], ('q33',): u[1] * v[1]}
def L1v(x, eps):  # Li_1(x) mod p, x and 1-x S-units: -(x^p lam(x) + (1-x)^p lam(1-x)) as vector in (q2,q3)
    if x == K(1): return (K(0), K(0))
    a, b, fx, f1 = lam(x), lam(1 - x), frob(x, eps), frob(1 - x, eps)
    return (-(fx * a[0] + f1 * b[0]), -(fx * a[1] + f1 * b[1]))
def relations(eps):
    rels = []
    for x in ARGS:
        fx = frob(x, eps)
        if (1 / x) in ARGS:                       # (I) inversion Li2(x) == x^p Li2(1/x)
            r = {}; add(r, G(x), K(1)); add(r, G(1 / x), -fx); rels.append(('I', (x,), r))
        r = {}; add(r, G(x), K(1)); add(r, G(1 - x), K(-1)); add(r, G(1 - 1 / x), -fx); rels.append(('G4', (x,), r))
    for x in ARGS:                                 # (5T) finite five-term relation
        for y in ARGS:
            fx, fy, cy, cx = frob(x, eps), frob(y, eps), y / (y - 1), x / (x - 1)
            r = {}
            add(r, G(1 - x), -fy); add(r, G(1 - y), -fx)
            add(r, G(cy * (1 - x)), fy - 1); add(r, G(cy), 1 - fy)
            add(r, G(cx * (1 - y)), fx - 1); add(r, G(cx), 1 - fx)
            add(r, G(x * y), K(1)); add(r, qprod(L1v(x, eps), L1v(y, eps)), K(1))
            rels.append(('5T', (x, y), r))
    return rels
def check_partB():
    # numerical checks at random points of R/p of the polynomial congruences used
    for p in [43, 47, 59, 61, 101, 103]:
        R.M = p
        for _ in range(3):
            while True:
                x = R(random.randrange(p), random.randrange(p)); y = R(random.randrange(p), random.randrange(p))
                try: c = y * (y - 1).inv(); x.inv(); (x - 1).inv(); break
                except ValueError: pass
            T = R(0); Hy = R(0); yj = R(1); xk = R(1)
            for k in range(1, p):
                xk = xk * x; T = T + xk * Hy * pow(k, -1, p); yj = yj * y; Hy = Hy + yj * pow(k, -1, p)
            yp = y ** p
            rhs = R(0) - yp * Lin(1 - x, p, 2) + (yp - 1) * (Lin(c * (1 - x), p, 2) - Lin(c, p, 2)) + Lin(y, p, 1) * Lin(x, p, 1)
            assert T == rhs, 'two-variable'
            T1 = R(0); H1 = R(0); xk = R(1)
            for k in range(1, p): xk = xk * x; T1 = T1 + xk * H1 * pow(k, -1, p); H1 = H1 + pow(k, -1, p)
            assert T1 == R(0) - Lin(1 - x, p, 2), 'T(x,1)'
            xp = x ** p; xi = x.inv()
            assert Lin(x, p, 2) == Lin(1 - x, p, 2) + xp * Lin(1 - xi, p, 2), 'G4'
            assert Lin(x, p, 2) == xp * Lin(xi, p, 2), 'inversion'
            # five-term (stuffle of two two-variable congruences)
            cy, cx = y * (y - 1).inv(), x * (x - 1).inv()
            g = lambda z: Lin(z, p, 2)
            five = (R(0) - yp * g(1 - x) - xp * g(1 - y) + (yp - 1) * (g(cy * (1 - x)) - g(cy)) + (xp - 1) * (g(cx * (1 - y)) - g(cx))
                    + g(x * y) + Lin(x, p, 1) * Lin(y, p, 1))
            assert five == R(0), '5T'
    say('B. two-variable congruence (general y), T(x,1), Granville (4), inversion, five-term relation at 3 random points of R/p, p in {43,47,59,61,101,103}: OK')
    # Li1 mod p^2 lemma and Li1 of S-units mod p
    for p in primes(5, 120):
        R.M = p * p
        for x in [K(2), K(-2), K(Fr(1, 2)), K(Fr(-1, 2)), W, -W, W / 3, -W / 3, K(-1)]:
            lhs = Lin(toR(x), p, 1)
            R.M = p ** 3; xp = toR(x) ** p; x1p = toR(1 - x) ** p
            Qx = (1 - xp - x1p); assert Qx.a % p == 0 and Qx.b % p == 0
            R.M = p; li2 = Lin(toR(1 - x), p, 2); R.M = p * p
            rhs = R(Qx.a // p, Qx.b // p) - R(p * li2.a, p * li2.b)
            assert lhs == rhs, ('Li1 mod p^2', p, x)
            # Li1 mod p from lam
            eps = 1 if p % 3 == 1 else -1
            q2 = (pow(2, p - 1, p * p) - 1) // p; q3 = (pow(3, p - 1, p * p) - 1) // p
            v = L1v(x, eps); R.M = p
            assert Lin(toR(x), p, 1) == toR(v[0]) * q2 + toR(v[1]) * q3, ('Li1 lam', p, x)
            R.M = p * p
    say('B. Li_1(x) == Q(x) - p Li_2(1-x) (mod p^2) and Li_1(x) == -(x^p lam(x)+(1-x)^p lam(1-x)) (mod p) at x in {+-2,+-1/2,+-w,+-w/3,-1}, 5<=p<120: OK')

# ================= Part C: certificates =================
def solve_comb(T, sub):
    atoms = sorted(set(k for (_, _, r) in sub for k in r) | set(T), key=str)
    m = len(sub); idx = {a: i for i, a in enumerate(atoms)}
    A = [[K(0)] * (m + 1) for _ in atoms]
    for j, (_, _, r) in enumerate(sub):
        for k, v in r.items(): A[idx[k]][j] = A[idx[k]][j] + v
    for k, v in T.items(): A[idx[k]][m] = A[idx[k]][m] + v
    rr, pc = 0, []
    for col in range(m):
        pr = next((i for i in range(rr, len(atoms)) if not A[i][col].iszero()), None)
        if pr is None: continue
        A[rr], A[pr] = A[pr], A[rr]; iv = A[rr][col].inv(); A[rr] = [x * iv for x in A[rr]]
        for i in range(len(atoms)):
            if i != rr and not A[i][col].iszero():
                c = A[i][col]; A[i] = [x - c * y for x, y in zip(A[i], A[rr])]
        pc.append(col); rr += 1
    if any(not A[i][m].iszero() for i in range(rr, len(atoms))): return None
    c = [K(0)] * m
    for i, col in enumerate(pc): c[col] = A[i][m]
    return c
# modular pre-selection of the relations involved (Gaussian elimination mod a large prime P == 1 mod 3)
P = 4611686018427388039
def _sqrtm3():
    q, s = P - 1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (P - 1) // 2, P) != P - 1: z += 1
    m, c, t, r = s, pow(z, q, P), pow(P - 3, q, P), pow(P - 3, (q + 1) // 2, P)
    while t != 1:
        i, tt = 0, t
        while tt != 1: tt = tt * tt % P; i += 1
        b = pow(c, 1 << (m - i - 1), P); m, c, t, r = i, b * b % P, t * b * b % P, r * b % P
    return r
RW = None
def km(k): return (k.a.numerator * pow(k.a.denominator, -1, P) + k.b.numerator * pow(k.b.denominator, -1, P) * RW) % P
def preselect(T, rels):
    piv = {}
    for idx, (_, _, r) in enumerate(rels):
        row = {k: km(v) for k, v in r.items() if km(v)}; prov = {idx: 1}
        while row:
            hit = next((a for a in row if a in piv), None)
            if hit is None: break
            c = row[hit]; pr, pp = piv[hit]
            for k, v in pr.items():
                nv = (row.get(k, 0) - c * v) % P
                if nv: row[k] = nv
                else: row.pop(k, None)
            for k, v in pp.items():
                nv = (prov.get(k, 0) - c * v) % P
                if nv: prov[k] = nv
                else: prov.pop(k, None)
        if not row: continue
        a = min(row, key=lambda k: (k[0] != 'G', str(k))); ci = pow(row[a], -1, P)
        piv[a] = ({k: v * ci % P for k, v in row.items()}, {k: v * ci % P for k, v in prov.items()})
    row = {k: km(v) for k, v in T.items() if km(v)}; prov = {}
    while True:
        hit = next((a for a in row if a in piv), None)
        if hit is None: break
        c = row[hit]; pr, pp = piv[hit]
        for k, v in pr.items():
            nv = (row.get(k, 0) - c * v) % P
            if nv: row[k] = nv
            else: row.pop(k, None)
        for k, v in pp.items(): prov[k] = (prov.get(k, 0) + c * v) % P
    return None if row else sorted(prov)
def certify(name, T, rels):
    sel = preselect(T, rels)
    if sel is None: return None
    sub = [rels[i] for i in sel]; c = solve_comb(T, sub)
    if c is None: return None
    tot = {}
    for (_, _, r), ci in zip(sub, c): add(tot, r, ci)
    add(tot, T, K(-1)); assert all(v.iszero() for v in tot.values()), name   # exact identity over Q(w)
    return [(n, args, ci) for (n, args, _), ci in zip(sub, c) if not ci.iszero()]

Y = lambda: add(add({}, G(W), K(2)), G(-W), K(2))           # Y = sum_{j<=h} (-3)^j/j^2 = 2(Li2(w)+Li2(-w))
def law(c22, c23, c33, cG, cY):
    t = {}
    for k, c in [('q22', c22), ('q23', c23), ('q33', c33)]: add(t, {(k,): K(1)}, K(c))
    add(t, G(K(-2)), K(cG)); add(t, Y(), K(cY)); return t
LAW_B1p = (Fr(-17, 3), 2, Fr(9, 2), Fr(-4, 3), Fr(-1, 2))       # B1' = (B1 - (10q2 - 9q3))/p mod p
LAW_B2 = (Fr(102, 5), Fr(-156, 5), Fr(27, 2), Fr(-12, 5), Fr(-3, 5))
LAW_chiL = (Fr(-4, 45), Fr(12, 45), 0, Fr(4, 45), Fr(6, 45))    # chi L(3-p,chi_-3) mod p
def target_B1p():
    t = {}
    add(t, {('q22',): K(1)}, K(-6)); add(t, {('q23',): K(1)}, K(9))
    add(t, G(1 - W), K(-1)); add(t, G(1 + W), K(-1)); add(t, G(K(2)), K(4)); add(t, G(K(3)), K(-2))
    add(t, G(K(Fr(1, 2))), K(-2)); add(t, G(K(Fr(3, 2))), K(-2))
    add(t, law(*LAW_B1p), K(-1)); return t
def target_L():   # chi L == (2/3)(Li2(z3) + Li2(z3^2)); target: that minus the law
    t = {}; add(t, G(Z3), K(Fr(2, 3))); add(t, G(Z3 * Z3), K(Fr(2, 3))); add(t, law(*LAW_chiL), K(-1)); return t
def target_LG3():  # the form quoted in rem:halfsplitWZrows(2): 15 chi L == 4q2^2-12q2q3+3q3^2-4Li2(-2)-2Li2(-3)+2Y
    t = {}; add(t, G(Z3), K(10)); add(t, G(Z3 * Z3), K(10))
    for k, c in [('q22', 4), ('q23', -12), ('q33', 3)]: add(t, {(k,): K(1)}, K(-c))
    add(t, G(K(-2)), K(4)); add(t, G(K(-3)), K(2)); add(t, Y(), K(-2)); return t
# ---- B2 reduced to G-atoms (symbolic backend of closed_forms at n = h, t = -3/4, mod p) ----
SQ = {}
for r_ in [K(1), K(2), K(Fr(1, 2)), W, W / 3, W / 2, W * Fr(-2, 3)]:
    SQ[r_ * r_] = r_
class E:
    def __init__(s, d=None): s.d = dict(d or {})
    def __add__(s, o): r = dict(s.d); add(r, o.d, K(1)); return E(r)
    def __sub__(s, o): r = dict(s.d); add(r, o.d, K(-1)); return E(r)
    def __rmul__(s, c): r = {}; add(r, s.d, c if isinstance(c, K) else K(c)); return E(r)
def B2_symbolic(eps):
    def N1v(a):
        A = SQ[a]; u, v = L1v(A, eps), L1v(-A, eps); return (u[0] + v[0], u[1] + v[1])
    def N2(a): A = SQ[a]; r = {}; add(r, G(A), K(2)); add(r, G(-A), K(2)); return E(r)
    def T(x, y):
        r = {}
        if y == K(1): add(r, G(1 - x), K(-1)); return E(r)
        fy = frob(y, eps); c = y / (y - 1)
        add(r, G(1 - x), -fy); add(r, G(c * (1 - x)), fy - 1); add(r, G(c), 1 - fy); add(r, qprod(L1v(y, eps), L1v(x, eps)), K(1))
        return E(r)
    def N11(a, b):
        A, B = SQ[a], SQ[b]; e = N2(a * b)
        for e1 in (1, -1):
            for e2 in (1, -1): e = e + T(e1 * A, e2 * B)
        return e
    Hn = (K(-2), K(0))                    # H_h == -2 q2 (mod p)
    def vec(e): return e
    cst = dict(sn=K(1), tn=K(eps), sgn=K(eps), Hn=Hn, H2n=K(0),
               mul=lambda a, b: a * b if isinstance(b, E) else E(),
               sub=lambda a, b: (E() - b) if a == 0 or (isinstance(a, K) and a.iszero()) else a - b,
               add=lambda a, b: a + b,
               mul2=lambda a, b, c: E(qprod(b, (c * b[0], c * b[1]))) if not isinstance(c, tuple) else 2 * E(qprod(b, c)),
               SH=lambda sg, sgn: (sgn * (N1v(K(1))[0] - N1v(1 / sg)[0]), sgn * (N1v(K(1))[1] - N1v(1 / sg)[1])))
    # mul2(Hn,Hn,sgn) = sgn*Hn^2 ; mul2(2,Hn,SH) = 2 Hn*SH
    def mul2(a, b, c):
        if isinstance(c, tuple): return E(qprod(b, c)) if a == 1 else (a * E(qprod(b, c)))
        return c * E(qprod(a, b))
    cst['mul2'] = mul2
    cst['sub'] = lambda a, b: (E() - b) if (isinstance(a, K) and a.iszero()) else (a - b)
    cst['mul'] = lambda a, b: a * b
    t = K(Fr(-3, 4))
    c = closed_forms(None, t, None, N2, N11, cst, lambda c, e: c * e)
    s = 1 + t
    SHs = (N1v(K(1))[0] - N1v(1 / s)[0], N1v(K(1))[1] - N1v(1 / s)[1])
    S1s = (N1v(s)[0] - N1v(K(1))[0], N1v(s)[1] - N1v(K(1))[1])
    P5 = E(qprod(Hn, (SHs[0] - S1s[0], SHs[1] - S1s[1]))) - c['Psi']
    B2 = 4 * c['P1'] + 2 * c['P2'] - K(Fr(1, 2)) * c['P3'] + K(Fr(1, 2)) * c['P4'] - 2 * P5
    return {k: v for k, v in B2.d.items() if not v.iszero()}
def target_B2(eps):
    t = dict(B2_symbolic(eps)); add(t, law(*LAW_B2), K(-1)); return t

def run_partC():
    global RW
    RW = _sqrtm3()
    certs = {}
    for eps in (1, -1):
        rels = relations(eps)
        for name, T in [("B1'", target_B1p()), ('B2', target_B2(eps)), ('chiL', target_L()), ('chiL (Li2(-3) form)', target_LG3())]:
            c = certify(name, T, rels)
            assert c is not None, (name, eps)
            certs[(name, eps)] = c
            kinds = {}
            for n_, _, _ in c: kinds[n_] = kinds.get(n_, 0) + 1
            dens = 1
            for _, _, ci in c: dens = math.lcm(dens, ci.a.denominator, ci.b.denominator)
            say(f"C. {name:20s} p == {'1' if eps == 1 else '2'} mod 3: exact Q(w)-certificate with {len(c)} instances {kinds}; lcm of denominators = {dens} = {sorted(set(_factor(dens)))}")
    return certs
def _factor(n):
    f, d = [], 2
    while n > 1:
        while n % d == 0: f.append(d); n //= d
        d += 1
    return f

# ================= Part D: per-prime checks =================
def Lval(p):  # L(3-p, chi_-3) mod p from the data table (p >= 7), and via (2/9) H^{(2)}_{[p/3]}
    return None
LD = {}
try:
    import os
    for line in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'lvals', 'odd_-3.txt')):
        a, b = line.split(); LD[int(a)] = int(b)
except OSError: pass
def bern_L(p):  # exact L(3-p,chi_-3) = -B_{p-2,chi}/(p-2), B_{n,chi} = 3^(n-1)(B_n(1/3)-B_n(2/3))
    from fractions import Fraction as F
    n = p - 2; B = [F(1)]
    for m in range(1, n + 1): B.append(-sum(math.comb(m + 1, k) * B[k] for k in range(m)) / (m + 1))
    Bn = lambda x: sum(math.comb(n, k) * B[k] * F(x) ** (n - k) for k in range(n + 1))
    return -F(3) ** (n - 1) * (Bn(F(1, 3)) - Bn(F(2, 3))) / n
def per_prime(p):
    h = (p - 1) // 2; chi = 1 if p % 3 == 1 else -1; eps = chi
    q2e = Fr(pow(2, p - 1) - 1, p); q3e = Fr(pow(3, p - 1) - 1, p)
    M2 = p * p
    q2 = fmod(q2e, M2); q3 = fmod(q3e, M2)
    R.M = p
    g = lambda x: Lin(toR(K(x) if not isinstance(x, K) else x), p, 2)
    Li_m2 = g(-2).a; Yv = sum(pow(-3, j, p) * pow(j * j, -1, p) for j in range(1, h + 1)) % p
    assert (g(W) + g(-W)) * 2 == R(Yv)
    def lawval(cs): return (fmod(cs[0], p) * q2 * q2 + fmod(cs[1], p) * q2 * q3 + fmod(cs[2], p) * q3 * q3 + fmod(cs[3], p) * Li_m2 + fmod(cs[4], p) * Yv) % p
    # direct B1 mod p^2, B2 mod p
    inv = [0] + [pow(k, -1, M2) for k in range(1, p)]
    H = [0] * p; H2 = [0] * p
    for k in range(1, p): H[k] = (H[k - 1] + inv[k]) % M2; H2[k] = (H2[k - 1] + inv[k] * inv[k]) % M2
    u = fmod(Fr(-3, 4), M2); c = 1; B1 = 0; B2 = 0; half = fmod(Fr(1, 2), M2)
    for j in range(1, h + 1):
        c = c * (h - j + 1) % M2 * inv[j] % M2 * u % M2
        e = (H[h] - H[h - j] - 2 * H[j - 1]) % M2
        B1 += c * e; B2 += c * (4 * H2[j - 1] - half * (H2[h] - H2[h - j]) + half * e * e)
    B1 %= M2; B2 %= p
    res = {}
    d1 = (B1 - (10 * q2 - 9 * q3)) % M2
    res["B1 mod p^2"] = d1 % p == 0 and d1 // p == lawval(LAW_B1p) if 5 not in (p,) or True else None
    res["B2 mod p"] = (p in (5,)) or B2 == lawval(LAW_B2)
    Lp = LD.get(p, None)
    Lex = bern_L(p); Lmod = fmod(Lex, p)
    if Lp is not None: assert Lp == Lmod
    H2third = sum(pow(k * k, -1, p) for k in range(1, p // 3 + 1)) % p
    res["chiL == (2/9)H2_[p/3] == (2/3)(Li2(z3)+Li2(z3^2))"] = (chi * Lmod % p == fmod(Fr(2, 9), p) * H2third % p
                                                           == (toR(K(Fr(2, 3))) * (g(Z3) + g(Z3 * Z3))).a)
    res["chiL law"] = (p in (5,)) or chi * Lmod % p == lawval(LAW_chiL)
    # K'/p mod p^2 and T mod p^3, S_lo mod p^4
    M4 = p ** 4
    def rf(a, m):
        r = Fr(1)
        for i in range(m): r *= a + i
        return r
    Kp = 18 * Fr(36) ** (-h - 1) * Fr(4, 3) ** (h + 1) * rf(Fr(1, 2), p) * rf(p + Fr(1, 2), h + 1) / (rf(Fr(1, 2), h + 1) * math.factorial(h) ** 2)
    kp = Kp / p
    res["K'/p == chi(1 + p(2q2 - 3q3/2)) mod p^2"] = fmod(kp, M2) == chi * (1 + p * (2 * q2 - fmod(Fr(3, 2), M2) * q3)) % M2
    Tv = sum(rf(Fr(1, 2), j) / math.factorial(j) * Fr(3, 4) ** j * rf(Fr(-p, 2), j) / rf(Fr(-3 * p, 2), j) for j in range(1, h + 1))
    M3 = p ** 3
    B1l = (10 * q2 - 9 * q3 + p * lawval(LAW_B1p)) % M2
    Tlaw = fmod(Fr(1, 3), M3) * ((pow(pow(2, p - 1, M3), -1, M3) - 1) - fmod(Fr(p, 2), M3) * B1l + fmod(Fr(p * p, 4), M3) * (lawval(LAW_B2) if p != 5 else B2)) % M3
    res["T mod p^3 from the laws"] = fmod(Tv, M3) == Tlaw
    a = Fr(1); S = Fr(0)
    for k in range(h + 1):
        if k > 0: a *= Fr((2 * k - 1) * (4 * k - 3) * (4 * k - 1), 32 * k ** 3)
        S += (8 * k + 1) * a / Fr(9) ** k
    res["S_lo == chi p + p^3 L/4 mod p^4"] = fmod(S, M4) == (chi * p + p ** 3 * fmod(Lex / 4, p)) % M4
    return res

if __name__ == '__main__':
    random.seed(1)
    say(f'Row 12 p^3 digit: halfsplit_row12_p3.py PMAX={PMAX}')
    check_partA()
    check_partB()
    certs = run_partC()
    fails = {}; n = 0
    for p in primes(5, PMAX):
        r = per_prime(p); n += 1
        for k, v in r.items():
            if not v: fails.setdefault(k, []).append(p)
    say(f'D. per-prime checks at all {n} primes 5<=p<{PMAX} (B1 law, B2 law, chi L law skipped at p=5 where a coefficient has 5 in the denominator):')
    for k in r: say(f'   {k}: ' + ('OK' if k not in fails else f'FAILS at {fails[k]}'))
    say('Certificates (relation type, arguments, coefficient):')
    for (name, eps), c in certs.items():
        say(f'--- {name}, p == {"1" if eps == 1 else "2"} mod 3 ---')
        for n_, args, ci in c: say(f'   {ci}  * {n_}{tuple(args)}')
    import os
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'anomalous', 'outside', 'halfsplit_row12_p3.txt')
    open(out, 'w').write('\n'.join(OUT) + '\n')
