"""L8 at 1/64: the hypergeometric side at the quartic point y0 = y(t0) (rem:p3L8(6)).
On the t-line, S(x) = (1 + 6 theta_x) F_C(x) = alpha(t) H(y) + beta(t) theta_y H(y), H = sum C(2k,k)^3 y^k, with
  alpha = (32t^2-1)(11264t^4-3840t^3+192t^2+24t-1)/((32t^2-16t+1)(32t^2-8t+1)),
  beta  = 6(32t^2-1)^2(128t^2-32t+1)/((32t^2-16t+1)(32t^2-8t+1)),  y = t(1-4t)(1-8t)^2,
and t0 a root of 1024t^4-2048t^3+704t^2-64t+1 (x(t0) = 1/64), t0 in Q(sqrt2, sqrt3).
Checks:
 (a) archimedean: sum (alpha+beta k) C(2k,k)^3 y0^k = 8/pi at the real root t0 ~ 0.0196;
 (b) split primes p == +-1 (mod 24), every root t0 in Z_p:  T_p = sum_{k<p}(alpha+beta k) C(2k,k)^3 y0^k
     satisfies T_p == alpha chi_{-4}(p) p (mod p^3)  (no p^2 term), 7 <= p < 1200;
 (c) the p^3 term: T_p/alpha == chi_{-4}(p) p + p^3 sum_{D in {-4,-8,-3,-24}} kappa_D(t0) L(3-p,chi_D) (mod p^4),
     kappa_D a cubic polynomial in t0 with rational coefficients, fitted on one root at each split prime < 1300,
     checked at every root of every split prime 1300 < p < 2000;
 (d) other primes: in (Z/p^4)[t]/(quartic), T_p/alpha is divisible by p but not == chi p mod p^3 (a p^2 term), p < 300.
Run: python3 -I scripts/l8_64_quartic_good_side.py"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from math import comb
from fractions import Fraction as Fr
from fit_p2 import lll_fit
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
QUART = [-1024, 2048, -704, 64, -1]
def roots_mod(coeffs, p, e):
    f = lambda v, M: sum(c * pow(v, len(coeffs) - 1 - i, M) for i, c in enumerate(coeffs)) % M
    df = [c * (len(coeffs) - 1 - i) for i, c in enumerate(coeffs[:-1])]
    fd = lambda v, M: sum(c * pow(v, len(df) - 1 - i, M) for i, c in enumerate(df)) % M
    M = p ** e; out = []
    for r in (r for r in range(p) if f(r, p) == 0):
        v = r
        for _ in range(e + 1): v = (v - f(v, M) * pow(fd(v, M), -1, M)) % M
        out.append(v)
    return out
def data(p, e=4):
    M = p ** e; res = []
    for t in roots_mod(QUART, p, e):
        den = (32 * t * t - 16 * t + 1) * (32 * t * t - 8 * t + 1) % M
        if den % p == 0: continue
        di = pow(den, -1, M)
        a = (32 * t * t - 1) * (11264 * t ** 4 - 3840 * t ** 3 + 192 * t * t + 24 * t - 1) * di % M
        b = 6 * (32 * t * t - 1) ** 2 * (128 * t * t - 32 * t + 1) * di % M
        y = t * (1 - 4 * t) * (1 - 8 * t) ** 2 % M
        T = sum((a + b * k) * comb(2 * k, k) ** 3 * pow(y, k, M) for k in range(p)) % M
        res.append((t, a, b, y, T))
    return res
LD = {D: {int(a): int(b) for a, b in (l.split()[:2] for l in open(os.path.join(ROOT, 'data', 'lvals', f'odd_{D}.txt')))} for D in (-4, -8, -3, -24)}
def rows(pmin, pmax, allroots=False):
    out = []
    for p in sp.primerange(pmin, pmax):
        if p % 24 not in (1, 23): continue
        M = p ** 4; eps = 1 if p % 4 == 1 else -1
        rs = [d for d in data(p) if d[1] % p]
        for t, a, b, y, T in (rs if allroots else rs[:1]):
            r = T * pow(a, -1, M) % M
            if (r - eps * p) % p ** 3: out.append((p, None, None, t)); continue
            out.append((p, ((r - eps * p) % M) // p ** 3, [pow(t, i, p) * LD[D][p] % p for D in (-4, -8, -3, -24) for i in range(4)], t))
    return out
mon=[Fr(1,1024),Fr(-1,16),Fr(11,16),Fr(-2),Fr(1)]
def setup(p):
    M=p**4
    m=[c.numerator*pow(c.denominator,-1,M)%M for c in mon]
    def mul(a,b):
        c=[0]*7
        for i in range(4):
            if a[i]:
                for j in range(4): c[i+j]+=a[i]*b[j]
        for d in range(6,3,-1):
            q=c[d]%M
            if q:
                for i in range(5): c[d-4+i]-=q*m[i]
        return [x%M for x in c[:4]]
    def add(a,b): return [(x+y)%M for x,y in zip(a,b)]
    def sc(a,k): return [x*k%M for x in a]
    def pw(a,e):
        r=[1,0,0,0]
        while e:
            if e&1: r=mul(r,a)
            a=mul(a,a); e>>=1
        return r
    def poly(cs):  # evaluate integer poly (low->high) at t
        r=[0,0,0,0]; tp=[1,0,0,0]; T=[0,1,0,0]
        for c in cs: r=add(r,sc(tp,c)); tp=mul(tp,T)
        return r
    def inv(a):
        # solve via linear algebra mod M: matrix of multiplication by a
        cols=[mul(a,[1 if i==j else 0 for i in range(4)]) for j in range(4)]
        Mt=sp.Matrix(4,4,lambda i,j: cols[j][i])
        Minv=Mt.inv_mod(M)
        v=Minv*sp.Matrix([1,0,0,0]); return [int(x)%M for x in v]
    return M,mul,add,sc,pw,poly,inv
def T_over_alpha(p):
    M,mul,add,sc,pw,poly,inv=setup(p)
    t2=poly([0,0,1])
    den=mul(poly([1,-16,32]),poly([1,-8,32]))
    a=mul(mul(poly([-1,0,32]),poly([-1,24,192,-3840,11264])),inv(den))
    b=sc(mul(mul(pw(poly([-1,0,32]),2),poly([1,-32,128])),inv(den)),6)
    y=mul(mul(poly([0,1,-4]),poly([1,-8])),poly([1,-8]))
    T=[0,0,0,0]; yk=[1,0,0,0]
    for k in range(p):
        T=add(T,sc(add(a,sc(b,k)),comb(2*k,k)**3)) if False else add(T,sc(mul(add(a,sc(b,k)),yk),comb(2*k,k)**3%M))
        yk=mul(yk,y)
    return mul(T,inv(a)),M
if __name__ == '__main__':
    import mpmath as mm
    mm.mp.dps = 30
    t = sp.symbols('t')
    t0 = sp.nsolve(sp.Poly(QUART, t).as_expr(), t, 0.0196)
    a0 = mm.mpf(str(sp.N((32*t0**2-1)*(11264*t0**4-3840*t0**3+192*t0**2+24*t0-1)/((32*t0**2-16*t0+1)*(32*t0**2-8*t0+1)), 30)))
    b0 = mm.mpf(str(sp.N(6*(32*t0**2-1)**2*(128*t0**2-32*t0+1)/((32*t0**2-16*t0+1)*(32*t0**2-8*t0+1)), 30)))
    y0 = mm.mpf(str(sp.N(t0*(1-4*t0)*(1-8*t0)**2, 30)))
    print('(a) pi * sum (alpha+beta k) C(2k,k)^3 y0^k =', mm.nstr(mm.pi * sum((a0 + b0 * k) * comb(2 * k, k) ** 3 * y0 ** k for k in range(300)), 20))
    rb = rows(7, 1200, allroots=True)
    print('(b) split primes < 1200, all roots: no p^2 term at', sum(1 for r in rb if r[1] is not None), 'of', len(rb))
    names = [f't^{i} L{D}' for D in (-4, -8, -3, -24) for i in range(4)]
    tr = [r for r in rows(23, 1300) if r[1] is not None]
    sol = lll_fit([(p, c) for p, c, f, _ in tr], [[f[j] for p, c, f, _ in tr] for j in range(len(names))])
    b = min(sol, key=lambda v: max(abs(x) for x in v)); coef = [Fr(x, b[-1]) for x in b[:-1]]
    print('(c) fit on', len(tr), 'primes:', {n: str(c) for n, c in zip(names, coef) if c})
    ok = tot = 0
    for p, c, f, _ in rows(1300, 2000, allroots=True):
        if c is None or any(q.denominator % p == 0 for q in coef): continue
        tot += 1; ok += (sum(q.numerator * pow(q.denominator, -1, p) * v for q, v in zip(coef, f)) - c) % p == 0
    print('(c) held out, all roots of split primes 1300 < p < 2000:', ok, '/', tot)
    bad = good = 0
    for p in sp.primerange(11, 300):
        if p % 24 in (1, 23): continue
        try: r, M = T_over_alpha(p)
        except Exception: continue
        chi = 1 if p % 4 == 1 else -1
        d = [(x - (chi * p if i == 0 else 0)) % M for i, x in enumerate(r)]
        if all(x % p == 0 for x in r) and not all(x % p ** 3 == 0 for x in d): bad += 1
        else: good += 1
    print('(d) non-split primes 11 <= p < 300: T_p/alpha divisible by p with a p^2 term at', bad, 'of', bad + good)
