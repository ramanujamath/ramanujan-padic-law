"""Tools for the numerical survey of the mod p^4 law for Apery-like 1/pi series (notes/apery_like_survey.md).

Law tested:  S_p = sum_{n<p} (A + B n) u_n z^n  ==  A chi(p) p + c p^3 L(3-p, chi)   (mod p^4),  c rational.
All congruence tests are exact modular arithmetic; z, B/A, chi and c are found by rational reconstruction.
"""
import math, itertools
from fractions import Fraction as Fr
import sympy as sp
from sympy.ntheory.modular import crt
from mpmath import mp, mpf, exp, pi, sqrt

# ---------- series arithmetic (exact) ----------
def mul(a, b, N):
    c = [Fr(0)] * N
    for i, x in enumerate(a[:N]):
        if x:
            for j in range(N - i):
                c[i + j] += x * b[j]
    return c

def inv(a, N):
    b = [Fr(0)] * N; b[0] = 1 / Fr(a[0])
    for n in range(1, N):
        b[n] = -sum(a[k] * b[n - k] for k in range(1, n + 1)) / a[0]
    return b

def exps(a, N):  # exp of a series with a[0] = 0
    e = [Fr(0)] * N; e[0] = Fr(1); da = [k * a[k] for k in range(N)]
    for n in range(1, N):
        e[n] = sum(da[k] * e[n - k] for k in range(1, n + 1)) / n
    return e

def revert(x, N):
    """compositional inverse of x(q) = q + ..., by Lagrange inversion: q(x)"""
    h = inv([x[k + 1] for k in range(N - 1)] + [Fr(0)], N)   # q/x(q)
    out = [Fr(0)] * N; pw = [Fr(1)] + [Fr(0)] * (N - 1)
    for n in range(1, N):
        pw = mul(pw, h, N); out[n] = pw[n - 1] / n
    return out

def compose(f, g, N):
    out = [Fr(0)] * N; pw = [Fr(1)] + [Fr(0)] * (N - 1)
    for k in range(N):
        if f[k]:
            for i in range(N): out[i] += f[k] * pw[i]
        pw = mul(pw, g, N)
    return out

# ---------- recurrences, log solution, mirror map ----------
def guess_rec(u, J, d, NN=None):
    NN = NN or len(u)
    rows = [[(n - j) ** e * u[n - j] for j in range(J + 1) for e in range(d + 1)] for n in range(J, NN)]
    ns = sp.Matrix(rows).nullspace()
    if len(ns) != 1: return None
    v = ns[0]; v = v * sp.lcm([x.q for x in v])
    return [[int(v[j * (d + 1) + e]) for e in range(d + 1)] for j in range(J + 1)]

def Qval(Q, j, x): return sum(c * x ** e for e, c in enumerate(Q[j]))
def Qder(Q, j, x): return sum(e * c * x ** (e - 1) for e, c in enumerate(Q[j]) if e)

def extend(u, Q, K):
    s = list(u)
    while len(s) < K:
        n = len(s); val = -sum(Qval(Q, j, n - j) * s[n - j] for j in range(1, len(Q)))
        q, r = divmod(val, Qval(Q, 0, n)); assert r == 0; s.append(q)
    return s

def logsol(u, Q, N):
    g = [Fr(0)] * N
    for n in range(1, N):
        rhs = -sum(Qder(Q, j, n - j) * u[n - j] for j in range(len(Q)) if n - j >= 0)
        rhs -= sum(Qval(Q, j, n - j) * g[n - j] for j in range(1, len(Q)) if n - j >= 0)
        g[n] = Fr(rhs, Qval(Q, 0, n))
    return g

def mirror(u, Q, N=150):
    """t(q) with F = sum u_n t^n, q = t exp(G/F); returns ints or None if not integral"""
    uu = [Fr(x) for x in u[:N]]; g = logsol(uu, Q, N); r = mul(g, inv(uu, N), N)
    h = exps([-x for x in r], N); t = [0] * N; pw = [Fr(1)] + [Fr(0)] * (N - 1)
    for n in range(1, N):
        pw = mul(pw, h, N); t[n] = pw[n - 1] / n
    if not all(x.denominator == 1 for x in t): return None
    return [int(x) for x in t]

# ---------- CM scan ----------
def evalt(c, q):
    s = mpf(0); qq = mpf(1)
    for a in c: s += a * qq; qq *= q
    return s

def ident(x, maxden=10 ** 14, tol=None):
    tol = tol or mpf(10) ** -40
    h0, h1, k0, k1 = 0, 1, 1, 0; y = x
    for _ in range(80):
        a = int(mp.floor(y)); h0, h1 = h1, a * h1 + h0; k0, k1 = k1, a * k1 + k0
        if k1 > maxden: return None
        if abs(x - mpf(h1) / k1) < tol: return Fr(h1, k1)
        f = y - a
        if f == 0: return Fr(h1, k1)
        y = 1 / f
    return None

def cmscan(t, ms, qmax=None, nmax=4000):
    """rational values of the q-series t at tau = i y, 1/2 + i y with y^2 = n/m, m in ms"""
    g = max(abs(float(t[-1])) ** (1 / (len(t) - 1)), 1.5) if not qmax else None
    found = {}
    for m in ms:
        for n in range(1, nmax):
            y = sqrt(mpf(n) / m); q0 = exp(-2 * pi * y)
            if q0 < mpf(10) ** -12: break
            if (qmax and q0 > qmax) or (not qmax and q0 * g > 0.35): continue
            for half in (0, 1):
                v = evalt(t, q0 * (-1 if half else 1)); z = ident(v)
                if z is not None and z != 0 and z not in found: found[z] = (n, m, half)
    return found

# ---------- p-adic tests ----------
def ratrec(a, m):
    r0, r1 = m, a % m; s0, s1 = 0, 1; B = math.isqrt(m // 2)
    while r1 > B:
        q = r0 // r1; r0, r1 = r1, r0 - q * r1; s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > B or math.gcd(r1, abs(s1)) != 1: return None
    return Fr(r1, s1)

def modp(x, p): return x.numerator * pow(x.denominator, -1, p) % p

def sums(u, z, p, mod):
    if z.denominator % p == 0 or z.numerator % p == 0: return None
    zi = z.numerator * pow(z.denominator, -1, mod) % mod; S0 = S1 = 0; t = 1
    for n in range(p):
        S0 = (S0 + u[n] * t) % mod; S1 = (S1 + n * u[n] * t) % mod; t = t * zi % mod
    return S0, S1

_B = {}
def bern(k):
    if k not in _B:
        b = sp.bernoulli(k); _B[k] = Fr(-1, 2) if k == 1 else Fr(int(b.p), int(b.q))
    return _B[k]

_BM = {}
def Lmodp(D, p, k=None):
    """L(1-k, chi_D) = -B_{k,chi}/k mod p, default k = p-2 (i.e. L(3-p, chi_D))"""
    k = p - 2 if k is None else k; f = abs(D)
    if p not in _BM: _BM[p] = [None if j == p - 1 else modp(bern(j), p) for j in range(p + 2)]
    Bj = _BM[p]; fi = pow(f, -1, p); tot = 0
    for a in range(1, f + 1):
        ch = sp.kronecker_symbol(D, a)
        if not ch: continue
        x = a * fi % p
        tot += ch * sum(math.comb(k, j) * (Bj[j] or 0) * pow(x, k - j, p) for j in range(k + 1))
    return (-pow(f, k - 1, p) * tot * pow(k, -1, p)) % p

FUND = []
for d in range(-6000, 6001):
    if d in (0, 1): continue
    if d % 4 == 1: m = abs(d)
    elif d % 4 == 0 and (d // 4) % 4 in (2, 3): m = abs(d) // 4
    else: continue
    if all(e == 1 for e in sp.factorint(m).values()): FUND.append(d)
FUND.append(1)

def disc_from(ch): return [d for d in FUND if all(sp.kronecker_symbol(d, p) == ch[p] for p in ch)]

def find_lambda(u, z, exp_=2, primes=None):
    primes = primes or list(sp.primerange(7, 120)); data = []
    for p in primes:
        mod = p ** exp_; r = sums(u, z, p, mod)
        if r is None: continue
        S0, S1 = r
        if S1 % p == 0: continue
        data.append((p, [(-(S0 - e * p) * pow(S1, -1, mod)) % mod for e in (1, -1)]))
        if len(data) == 6: break
    if len(data) < 3: return None
    mods = [p ** exp_ for p, _ in data]; M = math.prod(mods); best = None
    for combo in itertools.product(*[d[1] for d in data]):
        x = int(crt(mods, list(combo))[0]); lam = ratrec(x, M)
        if lam is not None and (best is None or abs(lam.numerator) + lam.denominator < abs(best.numerator) + best.denominator):
            best = lam
    return best

def chis(u, z, lam, primes, exp_):
    out = {}
    for p in primes:
        mod = p ** exp_; r = sums(u, z, p, mod)
        if r is None or lam.denominator % p == 0: continue
        S0, S1 = r; v = (S0 + lam.numerator * pow(lam.denominator, -1, mod) * S1) % mod
        out[p] = 1 if v == p % mod else (-1 if v == mod - p else 0)
    return out

def analyse(u, z, lam=None, P=None):
    """returns dict: lam=B/A, D, status ('law'/'mod p^3'/'mod p^2'/'fails p^2'), c"""
    P = P or list(sp.primerange(11, min(190, len(u))))
    lam = lam or find_lambda(u, z, 2)
    if lam is None: return dict(z=z, status='no lambda')
    ch2 = chis(u, z, lam, P, 2)
    if any(v == 0 for v in ch2.values()): return dict(z=z, lam=lam, status='fails p^2')
    Ds = disc_from(ch2)
    ch3 = chis(u, z, lam, P, 3); ok3 = all(v != 0 for v in ch3.values())
    if not ok3 or not Ds: return dict(z=z, lam=lam, D=Ds, status='mod p^2' if not ok3 else 'mod p^3')
    D = Ds[0]; res = []
    for p in P:
        if D % p == 0 or lam.denominator % p == 0 or z.numerator % p == 0 or z.denominator % p == 0: continue
        mod = p ** 4; S0, S1 = sums(u, z, p, mod); v = (S0 + lam.numerator * pow(lam.denominator, -1, mod) * S1) % mod
        w = (v - sp.kronecker_symbol(D, p) * p) % mod; r = (w // p ** 3) % p; Lp = Lmodp(D, p)
        if Lp: res.append((p, r * pow(Lp, -1, p) % p))
    half = res[:len(res) // 2]; M = math.prod(p for p, _ in half)
    c = ratrec(int(crt([p for p, _ in half], [x for _, x in half])[0]), M)
    if c is None: return dict(z=z, lam=lam, D=D, status='mod p^3, no rational c')
    good = sum(1 for p, x in res if c.denominator % p == 0 or modp(c, p) == x)
    return dict(z=z, lam=lam, D=D, status='law' if good == len(res) else f'law {good}/{len(res)}', c=c, nprimes=len(res))
