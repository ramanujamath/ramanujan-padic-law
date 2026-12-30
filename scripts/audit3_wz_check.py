"""Third audit (wave 5, task 4, 2026-12-30): independent re-derivation of the wave-4 WZ certificates.

Every certificate is checked twice, without reusing the hand-written term ratios of the proofs:
  (S) symbolically: each term is written as a product of Gamma functions (Pochhammer symbols and factorials),
      the relation is divided by one term and the quotients are simplified by sympy.gammasimp, then the
      resulting rational function is shown to be 0;
  (E) exactly: the relation is evaluated in exact rational arithmetic on an integer grid (with the convention
      1/m! = 0 for m < 0 where the proof uses it) and, for the j-shift pairs, at many rational j and also
      as a rational function of j for each fixed k <= KMAX (sympy).
Pairs checked:
  lem:L8mirrorWZ   (a = 1/4 and a = 3/4)          F_a(n,k-1) - F_a(n,k) = G_a(n+1,k) - G_a(n,k)
  lem:L8XWZ(1)     F(k,j+1) - r(j)F(k,j) = r(j)(G(k+1,j) - G(k,j)),  incl. k = 0 with G(1,j) = 1/(b-1)
  prop:L8SBproved(1)  same shape with H, rt, Gt, incl. k = 0 with Gt(1,j) = 2/(c-1)
  prop:halfsplitWZ (Zudilin's pair for Row 11)   F(n,k-1) - F(n,k) = G(n+1,k) - G(n,k), incl. n < k
Termination claims: Phi(N), Phi'(N) of lem:L8XWZ(3) and Psi(M) of prop:L8SBproved(2), N, M <= NMAX, exactly,
  with the recurrences used in the proofs, and a pole scan (no denominator of any term used vanishes).
prop:L8Xproved and prop:L8SBproved(3): the termwise reductions at every prime 11 <= p < PMAX, the units c and u,
  and the final congruences B_p == 0, S_B == 0 (mod p).
prop:halfsplitWZ: the two exact split identities, the valuations, G(h+1,k)/p^2 mod p, and both conclusions,
  at every prime 5 <= p < PMAX.
Usage: python3 scripts/audit3_wz_check.py [PMAX] [NMAX] [P6]   (behind the text: 1000 90 400)
Output: data/anomalous/outside/audit3_wz_check.txt"""
import sys, os
from fractions import Fraction as Fr
from math import factorial as fa
import sympy as sp

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
NMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 90
P6 = int(sys.argv[3]) if len(sys.argv) > 3 else 400   # prime range for the Row 11 checks (exact sums are large)
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); OUT.append(s)
FAIL = []
def check(name, ok):
    say(('  OK   ' if ok else '  FAIL ') + name)
    if not ok: FAIL.append(name)

def primes(lo, hi):
    return [q for q in range(lo, hi) if q > 1 and all(q % d for d in range(2, int(q ** .5) + 1))]
def rf(a, m):
    r = Fr(1)
    for i in range(m): r *= a + i
    return r
def vp(x, p):
    x = Fr(x)
    if x == 0: return 10 ** 9
    v, a, b = 0, x.numerator, x.denominator
    while a % p == 0: a //= p; v += 1
    while b % p == 0: b //= p; v -= 1
    return v
def md(x, p):
    x = Fr(x); assert x.denominator % p, (x, p)
    return x.numerator * pow(x.denominator, -1, p) % p
def legendre(a, p): return pow(a % p, (p - 1) // 2, p) if a % p else 0

# ---------------------------------------------------------------- symbolic helpers
n, k, j = sp.symbols('n k j')
R = sp.Rational
G_ = sp.gamma
def P(a, m): return G_(a + m) / G_(a)          # Pochhammer (a)_m as Gamma quotient
def zero_ratio(expr_terms, base):
    """sum of terms / base, each quotient simplified by gammasimp, then together -> must be 0"""
    tot = 0
    for t in expr_terms:
        tot += sp.gammasimp(sp.simplify(t / base))
    return sp.simplify(sp.together(sp.expand_func(tot))) == 0

def negctl():
    # a wrong certificate must be rejected by zero_ratio
    FXc = lambda x, y: (16 * x + 5 - 12 * y) * P(R(1, 2), x) * P(R(5, 4) - 3 * y, 2 * x) / (G_(x + 1) * P(R(5, 4) - y, x) ** 2 * 36 ** x)
    GXc = lambda x, y: 71 * x * (2 * x - 1) * (x + R(1, 4) - y) ** 2 * P(R(1, 2), x) * P(R(5, 4) - 3 * y, 2 * x - 3) / (G_(x + 1) * P(R(5, 4) - y, x) ** 2 * 36 ** x)
    rr = lambda y: (12 * y - 1) * (12 * y + 7) / (9 * (4 * y - 1) ** 2)
    bad1 = zero_ratio([FXc(k, j + 1), -rr(j) * FXc(k, j), -rr(j) * GXc(k + 1, j), rr(j) * GXc(k, j)], FXc(k, j))
    F11c = lambda x, y: (-1) ** (x + y) * (20 * x - 2 * y + 3) * P(R(1, 2), x) * P(R(1, 2), 2 * x + y) / (16 ** x * G_(x + 1) ** 2 * G_(x - y + 1) * P(R(1, 2), y) ** 2)
    G11c = lambda x, y: (-1) ** (x + y) * P(R(1, 2), x) * P(R(1, 2), 2 * x + y - 1) / (2 ** (4 * x - 4) * G_(x) ** 2 * G_(x - y + 1) * P(R(1, 2), y) ** 2)
    bad2 = zero_ratio([F11c(n, k - 1), -F11c(n, k), -G11c(n + 1, k), G11c(n, k)], F11c(n, k))
    return not bad1 and not bad2

say('Third audit: WZ certificates of wave 4 (lem:L8mirrorWZ, lem:L8XWZ, prop:L8Xproved, prop:L8SBproved, prop:halfsplitWZ)')
say(f'PMAX = {PMAX}, NMAX = {NMAX}, P6 = {P6} (Row 11)')
check('negative control: the symbolic test rejects a perturbed certificate (72 -> 71 in lem:L8XWZ, 2^(4n-5) -> 2^(4n-4) in Row 11)', negctl())

# ================================================================ lem:L8mirrorWZ
say('\n[1] lem:L8mirrorWZ')
def mirror(a):
    if a == R(1, 4):
        b, e = 1, lambda x: (4 * x - 1) * (4 * x - 3)
        Nk = lambda x: P(R(1, 2), x) * P(R(1, 4), x) ** 2 / (G_(x + 1) * P(R(1, 3), x) * P(R(2, 3), x))
    else:
        b, e = 2, lambda x: (4 * x - 1) * (4 * x + 1)
        Nk = lambda x: P(R(1, 2), x) * P(R(3, 4), x) ** 2 / (G_(x + 1) * P(R(2, 3), x) * P(R(4, 3), x))
    Fa = lambda x, y: Nk(y) * (8 * x + 6 * y + 8 * a - 1) * 36 ** x * P(a, x) * P(a + y, x) ** 2 / (P(b + 3 * y, 2 * x) * P(a + R(1, 2), x))
    Ga = lambda x, y: Nk(y) * e(x) / (3 * (2 * y - 1)) * 36 ** (x - 1) * P(a, x - 1) * P(a + y, x - 1) ** 2 / (P(b + 3 * y, 2 * x - 2) * P(a + R(1, 2), x - 1))
    return Fa, Ga, Nk, b, e
for a in (R(1, 4), R(3, 4)):
    Fa, Ga, Nk, b, e = mirror(a)
    okS = zero_ratio([Fa(n, k - 1), -Fa(n, k), -Ga(n + 1, k), Ga(n, k)], Fa(n, k))
    check(f'a={a}: relation symbolic (gammasimp)', okS)
    # exact grid
    ok = True
    for nn in range(1, 9):
        for kk in range(1, 9):
            val = sp.expand_func(Fa(nn, kk - 1) - Fa(nn, kk) - Ga(nn + 1, kk) + Ga(nn, kk))
            if sp.nsimplify(sp.simplify(val)) != 0: ok = False
    check(f'a={a}: relation exact, 1<=n,k<=8', ok)
    # F_a(n,0) and G_a(1,k)
    v = (lambda i: 9 ** i * P(R(1, 4), i) ** 3 / (G_(i + 1) * P(R(1, 2), i) * P(R(3, 4), i))) if a == R(1, 4) else \
        (lambda i: 9 ** i * P(R(3, 4), i) ** 3 / (G_(i + 1) * P(R(3, 2), i) * P(R(5, 4), i)))
    lin = 8 * n + 1 if a == R(1, 4) else 8 * n + 5
    check(f'a={a}: F_a(n,0) = (8n+{1 if a == R(1, 4) else 5}) v_n', all(sp.simplify(sp.expand_func(Fa(nn, 0) - lin.subs(n, nn) * v(nn))) == 0 for nn in range(12)))
    cst = 1 if a == R(1, 4) else 5
    check(f'a={a}: G_a(1,k) = {cst} N_a(k)/(2k-1)', all(sp.simplify(sp.expand_func(Ga(1, kk) - cst * Nk(kk) / (2 * kk - 1))) == 0 for kk in range(12)))

# ================================================================ lem:L8XWZ
say('\n[2] lem:L8XWZ (1): j-shift pair for the two 1/9 series')
bS = R(5, 4) - 3 * j
FX = lambda x, y: (16 * x + 5 - 12 * y) * P(R(1, 2), x) * P(R(5, 4) - 3 * y, 2 * x) / (G_(x + 1) * P(R(5, 4) - y, x) ** 2 * 36 ** x)
GX = lambda x, y: 72 * x * (2 * x - 1) * (x + R(1, 4) - y) ** 2 * P(R(1, 2), x) * P(R(5, 4) - 3 * y, 2 * x - 3) / (G_(x + 1) * P(R(5, 4) - y, x) ** 2 * 36 ** x)
rX = lambda y: (12 * y - 1) * (12 * y + 7) / (9 * (4 * y - 1) ** 2)
okS = zero_ratio([FX(k, j + 1), -rX(j) * FX(k, j), -rX(j) * GX(k + 1, j), rX(j) * GX(k, j)], FX(k, j))
check('relation symbolic in (k,j) (gammasimp)', okS)
# exact: rational functions of j for each fixed k (Pochhammer of fixed length = polynomial)
def rfS(a, m):
    if m >= 0:
        r = sp.Integer(1)
        for i in range(m): r *= a + i
        return r
    r = sp.Integer(1)
    for i in range(1, -m + 1): r /= a - i
    return r
def FXk(kk, y): return (16 * kk + 5 - 12 * y) * rfS(R(1, 2), kk) * rfS(R(5, 4) - 3 * y, 2 * kk) / (fa(kk) * rfS(R(5, 4) - y, kk) ** 2 * 36 ** kk)
def GXk(kk, y):
    if kk == 0: return sp.Integer(0)
    return 72 * kk * (2 * kk - 1) * (kk + R(1, 4) - y) ** 2 * rfS(R(1, 2), kk) * rfS(R(5, 4) - 3 * y, 2 * kk - 3) / (fa(kk) * rfS(R(5, 4) - y, kk) ** 2 * 36 ** kk)
KMAX = 14
ok = all(sp.cancel(FXk(kk, j + 1) - rX(j) * FXk(kk, j) - rX(j) * (GXk(kk + 1, j) - GXk(kk, j))) == 0 for kk in range(KMAX + 1))
check(f'relation as rational functions of j, each k = 0..{KMAX} (incl. k=0 with G(1,j) = 1/(b-1))', ok)
check('G(1,j) from the general formula equals 1/(b-1)', sp.cancel(GXk(1, j) - 1 / (bS - 1)) == 0)
check('(2) F(k,0) and F(k,-1/2) are the summands of rem:L8Xalg (k<=15)', all(
    sp.cancel(FXk(kk, 0) - (16 * kk + 5) * rfS(R(1, 2), kk) * rfS(R(5, 8), kk) * rfS(R(9, 8), kk) / (fa(kk) * rfS(R(5, 4), kk) ** 2 * 9 ** kk)) == 0 and
    sp.cancel(FXk(kk, R(-1, 2)) - (16 * kk + 11) * rfS(R(1, 2), kk) * rfS(R(11, 8), kk) * rfS(R(15, 8), kk) / (fa(kk) * rfS(R(7, 4), kk) ** 2 * 9 ** kk)) == 0
    for kk in range(16)))

say('\n[3] lem:L8XWZ (3): terminating sums Phi, Phi\'')
def FXq(kk, y):   # exact Fraction version
    return (16 * kk + 5 - 12 * y) * rf(Fr(1, 2), kk) * rf(Fr(5, 4) - 3 * y, 2 * kk) / (fa(kk) * rf(Fr(5, 4) - y, kk) ** 2 * 36 ** kk)
def rq(y): return Fr((12 * y - 1) * (12 * y + 7)) / (9 * (4 * y - 1) ** 2)
def Phi(N, s):
    y = Fr(8 * N + s, 12)
    # pole scan: (5/4 - y)_k, k <= N
    assert all(Fr(5, 4) - y + i != 0 for i in range(N + 1))
    return sum(FXq(kk, y) for kk in range(N + 1)), y
okP = okP2 = okR = True; nz = []
for N in range(NMAX + 1):
    v, y = Phi(N, 5); v2, y2 = Phi(N, 9)
    if (v == 0) != (N % 3 != 2): okP = False
    if (v2 == 0) != (N % 3 != 0): okP2 = False
    # termination of the full series at y: (b)_{2k} = 0 for k > N
    b = Fr(5, 4) - 3 * y
    if b != -2 * N: okR = False
    if N >= 3:
        for s, val, yy in ((5, v, y), (9, v2, y2)):
            prev = Phi(N - 3, s)[0]
            if val != rq(yy - 1) * rq(yy - 2) * prev: okR = False
            # no pole of r at yy-1, yy-2, and b != 1 there
            if 4 * (yy - 1) - 1 == 0 or 4 * (yy - 2) - 1 == 0 or Fr(5, 4) - 3 * (yy - 1) == 1 or Fr(5, 4) - 3 * (yy - 2) == 1: okR = False
    if N % 3 == 2 and v == 0: nz.append(N)
check(f'Phi(N) = 0 exactly iff N != 2 mod 3, N <= {NMAX}', okP)
check(f"Phi'(N) = 0 exactly iff N != 0 mod 3, N <= {NMAX}", okP2)
check('b = -2N at j_N; three-step recurrences Phi(N) = r(j-1)r(j-2)Phi(N-3) (both), no pole, b != 1 at j-1, j-2', okR)
check("base values Phi(0) = 0, Phi(1) = -8 + 8, Phi'(1) = -12 + 12, Phi'(2) = 0",
      Phi(0, 5)[0] == 0 and FXq(0, Fr(13, 12)) == -8 and FXq(1, Fr(13, 12)) == 8 and FXq(0, Fr(17, 12)) == -12 and FXq(1, Fr(17, 12)) == 12 and Phi(2, 9)[0] == 0)
say('  Phi(2), Phi(5), Phi\'(0), Phi\'(3) =', Phi(2, 5)[0], Phi(5, 5)[0], Phi(0, 9)[0], Phi(3, 9)[0])

say('\n[4] prop:L8Xproved: termwise reduction and B_p == 0 (mod p)')
def Bterms(p):
    if p % 4 == 1:
        m = (p - 1) // 4
        return m, {nn: Fr(fa(nn - 1), fa(m - nn) * fa(2 * nn - m - 1)) * (4 * nn + m) * (-36) ** nn / Fr(fa(m + nn), fa(m + 1) * fa(nn - 1))
                   if 2 * nn - m - 1 >= 0 else Fr(0) for nn in range(1, m + 1)}
    m = (p - 3) // 4
    def binom(a, b): return Fr(fa(a), fa(b) * fa(a - b)) if 0 <= b <= a else Fr(0)
    return m, {nn: (nn - 1) * binom(nn - 2, m - nn) * (4 * nn + m + 1) * (-36) ** nn / binom(m + nn + 1, m + 2) for nn in range(2, m + 1)}
okE = okC = okB = okU = True; c11 = None
for p in primes(11, PMAX):
    m, a = Bterms(p)
    if p % 4 == 1:
        c = Fr(fa(m - 1) * fa(m + 1) * (-36) ** m, fa(2 * m))
        js = Fr(p, 12); K = (m - 1) // 2
        for kk in range(m):
            ex = c * rf(Fr(-2 * m), kk) * rf(Fr(1 - m), 2 * kk) * (5 * m - 4 * kk) / (fa(kk) * rf(Fr(1 - m), kk) ** 2 * 36 ** kk)
            if a[m - kk] != ex: okE = False
    else:
        c = Fr(fa(m + 2) * fa(m - 2) * (1 - m) ** 2 * (-36) ** m, fa(2 * m + 1))
        js = Fr(p, 12) - Fr(1, 2); K = (m - 2) // 2
        for kk in range(m - 1):
            ex = c * rf(Fr(-2 * m - 1), kk) * rf(Fr(2 - m), 2 * kk) * (5 * m + 1 - 4 * kk) / (fa(kk) * rf(Fr(1 - m), kk) ** 2 * 36 ** kk)
            if a[m - kk] != ex: okE = False
        if p == 11: c11 = c
    if c.numerator % p == 0 or c.denominator % p == 0: okU = False if p != 11 else okU
    for kk in range(0, K + 1):
        if md(a[m - kk], p) != md(-c / 4 * FXq(kk, js), p): okC = False
    for kk in range(K + 1, m if p % 4 == 1 else m - 1):
        if md(a[m - kk], p) != 0: okC = False
    if md(sum(a.values()), p) != 0: okB = False
check(f'exact binomial forms of a_(m-k), both classes, 11 <= p < {PMAX}', okE)
check('c is a p-adic unit for every p (p = 11 included)', okU and c11 is not None and c11.numerator % 11 and c11.denominator % 11)
say(f'  p = 11: c = {c11} (unit mod 11: {c11.numerator % 11 != 0 and c11.denominator % 11 != 0})')
check('termwise a_(m-k) == -(c/4) F(k,j*) for k <= K, a_(m-k) == 0 for K < k (mod p)', okC)
check(f'B_p == 0 (mod p) at every prime 11 <= p < {PMAX}', okB)

say('\n[5] prop:L8SBproved: pair, Psi(M), S_B == 0 (mod p)')
HX = lambda x, y: (8 * x + 5 - 6 * y) * G_(x + 1) * P(R(3, 2) - 3 * y, 2 * x) / (P(R(3, 2), x) * P(R(3, 2) - y, x) ** 2 * 36 ** x)
GtX = lambda x, y: 36 * x * (2 * x + 1) * (x + R(1, 2) - y) ** 2 * G_(x + 1) * P(R(3, 2) - 3 * y, 2 * x - 3) / (P(R(3, 2), x) * P(R(3, 2) - y, x) ** 2 * 36 ** x)
rtX = lambda y: (6 * y - 1) * (6 * y + 1) / (9 * (2 * y - 1) ** 2)
okS = zero_ratio([HX(k, j + 1), -rtX(j) * HX(k, j), -rtX(j) * GtX(k + 1, j), rtX(j) * GtX(k, j)], HX(k, j))
check('relation symbolic in (k,j) (gammasimp)', okS)
def HXk(kk, y): return (8 * kk + 5 - 6 * y) * fa(kk) * rfS(R(3, 2) - 3 * y, 2 * kk) / (rfS(R(3, 2), kk) * rfS(R(3, 2) - y, kk) ** 2 * 36 ** kk)
def GtXk(kk, y):
    if kk == 0: return sp.Integer(0)
    return 36 * kk * (2 * kk + 1) * (kk + R(1, 2) - y) ** 2 * fa(kk) * rfS(R(3, 2) - 3 * y, 2 * kk - 3) / (rfS(R(3, 2), kk) * rfS(R(3, 2) - y, kk) ** 2 * 36 ** kk)
ok = all(sp.cancel(HXk(kk, j + 1) - rtX(j) * HXk(kk, j) - rtX(j) * (GtXk(kk + 1, j) - GtXk(kk, j))) == 0 for kk in range(KMAX + 1))
check(f'relation as rational functions of j, each k = 0..{KMAX} (incl. k=0 with Gt(1,j) = 2/(c-1))', ok)
check('Gt(1,j) from the general formula equals 2/(c-1)', sp.cancel(GtXk(1, j) - 2 / (R(3, 2) - 3 * j - 1)) == 0)
def HXq(kk, y): return (8 * kk + 5 - 6 * y) * fa(kk) * rf(Fr(3, 2) - 3 * y, 2 * kk) / (rf(Fr(3, 2), kk) * rf(Fr(3, 2) - y, kk) ** 2 * 36 ** kk)
def rtq(y): return Fr((6 * y - 1) * (6 * y + 1)) / (9 * (2 * y - 1) ** 2)
def Psi(M):
    y = Fr(2 * M + 3, 6)
    assert all(Fr(3, 2) - y + i != 0 for i in range(M // 2 + 1))
    return sum(HXq(kk, y) for kk in range(M // 2 + 1)), y
okP = okR = True
for M in range(1, 3 * NMAX):
    if M % 3 == 0: continue
    v, y = Psi(M)
    if v != 0: okP = False
    if M >= 7:
        prev = Psi(M - 6)[0]
        if v != rtq(y - 1) * rtq(y - 2) * prev: okR = False
        if 2 * (y - 1) - 1 == 0 or 2 * (y - 2) - 1 == 0 or Fr(3, 2) - 3 * (y - 1) == 1 or Fr(3, 2) - 3 * (y - 2) == 1: okR = False
check(f'Psi(M) = 0 for every M < {3 * NMAX} prime to 3', okP)
check('six-step recurrence for M >= 7, no pole, c != 1 at j-1, j-2', okR)
check('base values Psi(1) = 0, Psi(2) = -2+2, Psi(4) = -6+4+2, Psi(5) = -8+0+8',
      [HXq(kk, Fr(7, 6)) for kk in range(2)] == [-2, 2] and [HXq(kk, Fr(11, 6)) for kk in range(3)] == [-6, 4, 2]
      and [HXq(kk, Fr(13, 6)) for kk in range(3)] == [-8, 0, 8] and Psi(1)[0] == 0)
okT = okS0 = True
for p in primes(11, PMAX):
    if p % 4 == 1:
        m = (p - 1) // 4; K = m - 1
        w = [rf(Fr(3, 4), i) ** 3 * 9 ** i / (fa(i) * rf(Fr(3, 2), i) * rf(Fr(5, 4), i)) for i in range(K + 1)]
        T = [(8 * i + 5) * w[i] for i in range(K + 1)]; M = 2 * m - 1
    else:
        m = (p - 3) // 4; K = m
        w = [rf(Fr(1, 4), i) ** 3 * 9 ** i / (fa(i) * rf(Fr(1, 2), i) * rf(Fr(3, 4), i)) for i in range(K + 1)]
        T = [(8 * i + 1) * w[i] for i in range(K + 1)]; M = 2 * m
    js = Fr(p, 6)
    assert Fr(3, 2) - 3 * js == -M and 2 * M + 3 == p and K == M // 2
    u = Fr(md(T[K], p) * pow(md(HXq(0, js), p), -1, p))
    for kk in range(K + 1):
        if md(T[K - kk], p) != md(u * HXq(kk, js), p) or md(HXq(kk, 0), p) != md(HXq(kk, js), p): okT = False
    if md(sum(T), p) != 0: okS0 = False
check(f'termwise T_(K-k) == u H(k,j*) == u H(k,0) (mod p), j* = p/6, 11 <= p < {PMAX}', okT)
check(f'S_B == 0 (mod p) at every prime 11 <= p < {PMAX}', okS0)

# ================================================================ prop:halfsplitWZ
say('\n[6] prop:halfsplitWZ: Zudilin\'s pair for Row 11')
F11S = lambda x, y: (-1) ** (x + y) * (20 * x - 2 * y + 3) * P(R(1, 2), x) * P(R(1, 2), 2 * x + y) / (16 ** x * G_(x + 1) ** 2 * G_(x - y + 1) * P(R(1, 2), y) ** 2)
G11S = lambda x, y: (-1) ** (x + y) * P(R(1, 2), x) * P(R(1, 2), 2 * x + y - 1) / (2 ** (4 * x - 5) * G_(x) ** 2 * G_(x - y + 1) * P(R(1, 2), y) ** 2)
okS = zero_ratio([F11S(n, k - 1), -F11S(n, k), -G11S(n + 1, k), G11S(n, k)], F11S(n, k))
check('relation symbolic in (n,k) (gammasimp), generic n >= k', okS)
H = Fr(1, 2)
def F11(x, y):
    if x < y or x < 0: return Fr(0)
    return Fr((-1) ** (x + y) * (20 * x - 2 * y + 3)) * rf(H, x) * rf(H, 2 * x + y) / (Fr(16) ** x * fa(x) ** 2 * fa(x - y) * rf(H, y) ** 2)
def G11(x, y):
    if x < y or x < 1: return Fr(0)
    return Fr((-1) ** (x + y)) * rf(H, x) * rf(H, 2 * x + y - 1) / (Fr(2) ** (4 * x - 5) * fa(x - 1) ** 2 * fa(x - y) * rf(H, y) ** 2)
ok = all(F11(x, y - 1) - F11(x, y) == G11(x + 1, y) - G11(x, y) for x in range(0, 40) for y in range(1, 40))
check('relation exact on 0 <= n < 40, 1 <= k < 40 with 1/m! = 0 for m < 0 (covers n < k, n = k-1, n = 0)', ok)
def a4(i): return rf(H, i) * rf(Fr(1, 4), i) * rf(Fr(3, 4), i) / fa(i) ** 3
check('F(n,0) = (20n+3) a_n (-1/4)^n, n < 40', all(F11(x, 0) == (20 * x + 3) * a4(x) * Fr(-1, 4) ** x for x in range(40)))
check('the normalization 2^(4n-5) is forced: with G halved or doubled the relation fails', all(
    any(F11(x, y - 1) - F11(x, y) != c * (G11(x + 1, y) - G11(x, y)) for x in range(1, 8) for y in range(1, 8)) for c in (Fr(1, 2), 2)))
okX = okV = okT = okD = True
for p in primes(5, P6):
    h = (p - 1) // 2
    S = [(20 * i + 3) * a4(i) * Fr(-1, 4) ** i for i in range(p)]
    Slo, Shi = sum(S[:h + 1]), sum(S[h + 1:])
    if Slo != F11(h, h) + sum(G11(h + 1, y) for y in range(1, h + 1)): okX = False
    if Shi != sum(F11(x, h) for x in range(h + 1, p)) + sum(G11(p, y) - G11(h + 1, y) for y in range(1, h + 1)): okX = False
    if any(vp(F11(x, h), p) < 3 for x in range(h + 1, p)) or any(vp(G11(p, y), p) < 3 for y in range(1, h + 1)) or any(vp(G11(h + 1, y), p) != 2 for y in range(1, h + 1)):
        okV = False
    if any(md(G11(h + 1, y) / p ** 2, p) != md(Fr((-1) ** (h + 1), 2 * (h + 1 - y)), p) for y in range(1, h + 1)): okT = False
    q2 = Fr(pow(2, p - 1) - 1, p); chi = 1 if p % 4 == 1 else -1
    if md(Shi / p ** 2 + chi * q2, p) != 0 or (Slo - chi * (3 * p + q2 * p ** 2)).numerator % p ** 3 or vp(Slo - chi * (3 * p + q2 * p ** 2), p) < 3: okD = False
check(f'exact split identities for S_lo and S_hi, 5 <= p < {P6}', okX)
check('valuations: v(F(n,h)) >= 3 (h<n<p), v(G(p,k)) >= 3, v(G(h+1,k)) = 2', okV)
check('G(h+1,k)/p^2 == (-1)^(h+1)/(2(h+1-k)) (mod p)', okT)
check('S_hi == -(-1/p) q_p(2) p^2 and S_lo == (-1/p)(3p + q_p(2) p^2) (mod p^3)', okD)
# the mod p^4 version (wave 4 task 1, round 3): F(h,h), the boundary sum, both half laws
def euler_mod(nn, p):   # E_nn mod p from sum_{i} C(nn,2i) E_{2i} = 0 (nn even, nn >= 2)
    E = [1] + [0] * nn; Cr = [1]
    row = [1]
    for r in range(1, nn + 1):
        row = [1] + [(row[i - 1] + row[i]) % p for i in range(1, r)] + [1]
        if r % 2 == 0:
            E[r] = -sum(row[i] * E[i] for i in range(0, r, 2)) % p
    return E[nn]
ok4 = okF = okG = True
for p in primes(5, P6):
    h = (p - 1) // 2; chi = 1 if p % 4 == 1 else -1; q2 = Fr(pow(2, p - 1) - 1, p)
    S = [(20 * i + 3) * a4(i) * Fr(-1, 4) ** i for i in range(p)]
    Slo, Shi = sum(S[:h + 1]), sum(S[h + 1:])
    Fhh = F11(h, h); GS = sum(G11(h + 1, y) for y in range(1, h + 1))
    if vp(Fhh - 3 * chi * p, p) < 4 or Fhh != 3 * Fr(fa(3 * p - 2), 16 ** (p - 1) * fa(3 * h) * fa(h) * fa(p - 1)): okF = False
    if vp(GS - chi * p ** 2 * q2 / Fr(2) ** (p - 1), p) < 4: okG = False
    L = Fr(euler_mod(p - 3, p), 2) if p > 5 else None
    if vp(Slo - chi * p * (4 - Fr(1, 2 ** (p - 1))), p) < 4: ok4 = False
    if p > 5 and md((Shi + chi * p * (1 - Fr(1, 2 ** (p - 1)))) / p ** 3 - 6 * L, p) != 0: ok4 = False
check('F(h,h) = 3(3p-2)!/(16^(p-1)(3h)!h!(p-1)!) exactly and == 3(-1/p)p (mod p^4)', okF)
check('sum_k G(h+1,k) == (-1/p) p^2 q_p(2)/2^(p-1) (mod p^4)', okG)
check('S_lo == (-1/p)p(4-2^(1-p)), S_hi == -(-1/p)p(1-2^(1-p)) + 6p^3 L(3-p,chi_-4) (mod p^4), L = E_(p-3)/2 (p >= 7)', ok4)

# ================================================================ chain inputs (prop:L8micro64R, one-index form)
say('\n[7] (G64) chain: R(c) of prop:L8micro64R and the folded sequence W_t')
def Rdef(c):   # terminating sum, c or c+1/2 a non-positive integer
    tot, r = Fr(0), 0
    while True:
        t = rf(c + Fr(1, 4), r) * rf(c, r) * rf(c + Fr(1, 2), r) / rf(c + Fr(3, 4), r) ** 3 * (8 * r + 8 * c - 1) / Fr(9) ** r
        if rf(c, r) * rf(c + Fr(1, 2), r) == 0: break
        tot += t; r += 1
    return tot
v = lambda i: Fr(9) ** i * rf(Fr(1, 4), i) ** 3 / (fa(i) * rf(Fr(1, 2), i) * rf(Fr(3, 4), i))
vv = lambda i: Fr(9) ** i * rf(Fr(3, 4), i) ** 3 / (fa(i) * rf(Fr(3, 2), i) * rf(Fr(5, 4), i))
okR = all(Rdef(Fr(-kk)) == -sum((8 * i + 1) * v(i) for i in range(kk + 1)) / v(kk) and
          Rdef(Fr(-1, 2) - kk) == -sum((8 * i + 5) * vv(i) for i in range(kk + 1)) / vv(kk) for kk in range(40))
check('R(-k), R(-1/2-k) from the terminating sum equal the closed forms, k < 40', okR)
okT = all(8 * c * (2 * c + 1) * (4 * c + 1) * Rdef(c + 1) - 9 * (4 * c + 3) ** 3 * Rdef(c) == -9 * (4 * c + 3) ** 3 * (8 * c - 1)
          for c in [Fr(-kk) for kk in range(1, 40)] + [Fr(-1, 2) - kk for kk in range(1, 40)])
check('first-order recurrence 8c(2c+1)(4c+1)R(c+1) - 9(4c+3)^3R(c) = -9(4c+3)^3(8c-1) on both lattices', okT)
W = [Fr(1), Fr(1)]
for t in range(80): W.append(W[t] * Fr(9 * (2 * t + 1) ** 3, 4 * (t + 1) * (t + 2) * (2 * t + 3)))
check('W_(2i) = v_i, W_(2i+1) = v\'_i, i < 40', all(W[2 * i] == v(i) and W[2 * i + 1] == vv(i) for i in range(40)))

say('\nSUMMARY:', 'all checks passed' if not FAIL else f'{len(FAIL)} FAILED: ' + '; '.join(FAIL))
os.makedirs(os.path.join(ROOT, 'data/anomalous/outside'), exist_ok=True)
with open(os.path.join(ROOT, 'data/anomalous/outside/audit3_wz_check.txt'), 'w') as f:
    f.write('\n'.join(OUT) + '\n')
