"""Checks of the series-dependent inputs of the 1103 argument for all 21 rational Ramanujan series.

  weighted  S_p == A chi(p) p - (beta0 t / a(t)) p^3 D_{3,p}  (mod p^4), W g_0 = 0, D_{2,p} = 0   [exact]
  cm        delta_CM == -A/B at the CM point tau_0                                               [numerical]
  genus     [Z(Q_{l tau0};2) - Z(Q_{tau0};2)] / (2 L(2,chi) L(2,chi_real))                         [numerical]
  endpoint  sum_a chi(a) Lambda_p(zeta^a) == G(chi) L(3-p,chi)  (mod p)                            [exact]
  cformula  c == -kappa_l z B D_l(tau0) / (sqrt(1-z) L(2,chi))                                     [numerical]

Series are written sum (B n + A) a_n z^n with a_n = (1/2)_n (1/s)_n (1-1/s)_n / n!^3.
Usage: python3 verify_inputs.py [weighted|cm|genus|endpoint|cformula|all]   (needs sympy, mpmath)

NOTE: in this script B is the SLOPE and A the CONSTANT TERM, the reverse of the manuscript.
scripts/check_manuscript.py repeats these checks in the manuscript's notation.
"""
import sys, math
from fractions import Fraction as Fr
import sympy as sp, mpmath as mp

# name, s, z, B (slope), A (constant), D_chi, D_real, c, Re tau0, Im(tau0)^2
SERIES = [
 ('4n+1',2,Fr(-1),4,1,-4,8,Fr(2),'1/2','1/2'), ('6n+1',2,Fr(1,4),6,1,-4,12,Fr(-2),'0','3/4'),
 ('6n+1',2,Fr(-1,8),6,1,-8,8,Fr(1),'1/2','1'), ('42n+5',2,Fr(1,64),42,5,-4,28,Fr(-2),'0','7/4'),
 ('5n+1',3,Fr(-9,16),5,1,-3,1,Fr(5,2),'1/2','3/4'), ('6n+1',3,Fr(1,2),6,1,-3,8,Fr(-15,4),'0','2/3'),
 ('15n+2',3,Fr(2,27),15,2,-4,12,Fr(-20,9),'0','4/3'), ('33n+4',3,Fr(4,125),33,4,-3,5,Fr(-78,25),'0','5/3'),
 ('51n+7',3,Fr(-1,16),51,7,-3,17,Fr(15,2),'1/2','17/12'), ('9n+1',3,Fr(-1,80),9,1,-15,5,Fr(1,4),'1/2','25/12'),
 ('20n+3',4,Fr(-1,4),20,3,-4,5,Fr(6),'1/2','5/4'), ('8n+1',4,Fr(1,9),8,1,-3,8,Fr(-15,8),'0','3/2'),
 ('28n+3',4,Fr(-1,48),28,3,-3,12,Fr(15,8),'1/2','9/4'), ('10n+1',4,Fr(1,81),10,1,-8,5,Fr(-1,3),'0','5/2'),
 ('7n+1',4,Fr(32,81),7,1,-4,1,Fr(-10,3),'0','1'), ('65n+8',4,Fr(-256,3969),65,8,-7,1,Fr(20,3),'1/2','7/4'),
 ('260n+23',4,Fr(-1,324),260,23,-4,13,Fr(10,3),'1/2','13/4'), ('40n+3',4,Fr(1,2401),40,3,-3,24,Fr(-45,392),'0','9/2'),
 ('280n+19',4,Fr(1,9801),280,19,-11,8,Fr(-5,24),'0','11/2'), ('26390n+1103',4,Fr(1,99**4),26390,1103,-8,29,Fr(-5,1089),'0','29/2'),
 ('21460n+1123',4,Fr(-1,882**2),21460,1123,-4,37,Fr(50,147),'1/2','37/4')]
LEVEL = {2:4, 3:3, 4:2}            # family s -> level l
NBIN = {2:64, 3:108, 4:256}        # binomial normalisation t = z / NBIN
BETA0 = {2:8, 3:12, 4:24}          # constant term of D_0
SIGMA = {2:3, 3:5, 4:10}           # coefficient of sigma_p in H_p
KAPPA = {2:Fr(2), 3:Fr(10,3), 4:Fr(15,2)}

def modp(x, M): x = Fr(x); return (x.numerator * pow(x.denominator, -1, M)) % M

def weighted(p, s, z, B, A, D):
    t = z / NBIN[s]; gs = [[0]*p for _ in range(4)]
    for n in range(p):
        if s == 2: base = Fr(math.factorial(2*n)**3, math.factorial(n)**6); parts = [(2,2*n,3),(1,n,-6)]
        if s == 3: base = Fr(math.factorial(2*n)*math.factorial(3*n), math.factorial(n)**5); parts = [(2,2*n,1),(3,3*n,1),(1,n,-5)]
        if s == 4: base = Fr(math.factorial(4*n), math.factorial(n)**4); parts = [(4,4*n,1),(1,n,-4)]
        l = [Fr(0)]*4
        for k in range(1,4):
            l[k] = Fr((-1)**(k+1), k) * sum(e * m**k * sum(Fr(1, j**k) for j in range(1, N+1)) for m, N, e in parts)
        ex = [Fr(1), l[1], l[2] + l[1]**2/2, l[3] + l[1]*l[2] + l[1]**3/6]
        for k in range(4): gs[k][n] = base * ex[k]
    tp = modp(t, p)
    val = [(sum(modp(c,p)*pow(tp,n,p) for n,c in enumerate(g)) % p, sum(modp(c,p)*n*pow(tp,n,p) for n,c in enumerate(g)) % p) for g in gs]
    W = lambda k: (B*val[k][1] + A*val[k][0]) % p; g = lambda k: val[k][0]
    q = modp((t**(p-1) - 1)/p, p); sg = modp(sum(Fr(1, j*j) for j in range(1, p))/p, p); i2 = pow(2,-1,p); i6 = pow(6,-1,p)
    D3 = (W(3)+B*g(2) + q*(W(2)+B*g(1)) + q*q*i2*(W(1)+B*g(0)) + (q**3*i6 - SIGMA[s]*sg)*W(0)) % p
    D2 = (W(2)+B*g(1) + q*(W(1)+B*g(0)) + q*q*i2*W(0)) % p
    a, b, c = Fr(1,2), Fr(1,s), 1 - Fr(1,s); S = Fr(0); term = Fr(1)
    for n in range(p): S += term*(B*n + A); term *= (a+n)*(b+n)*(c+n)/Fr((n+1)**3)*z
    lhs = (modp(S, p**4) - A*sp.kronecker_symbol(D, p)*p) % p**4
    ok = lhs % p**3 == 0 and (lhs // p**3) % p == (-BETA0[s]*tp*pow(modp(1 - z, p), -1, p)*D3) % p
    return W(0) == 0, D2 == 0, ok

def run_weighted(pmax=100):
    for name, s, z, B, A, D, *_ in SERIES:
        r = [weighted(p, s, z, B, A, D) for p in sp.primerange(11, pmax) if (z.numerator*z.denominator*A*B*(1-z).numerator) % p]
        print(f"weighted  level {LEVEL[s]}  {name:12s} z={str(z):12s} primes={len(r):3d}  all hold: {all(all(x) for x in r)}")

# ---------------- numerical parts
mp.mp.dps = 30
def tau0(re, y2): return mp.mpf(sp.Rational(re)) + 1j*mp.sqrt(mp.mpf(sp.Rational(y2)))
def F0(s, z): return mp.hyp3f2(0.5, mp.mpf(1)/s, 1 - mp.mpf(1)/s, 1, 1, z)
def eta(t): q = mp.exp(2j*mp.pi*t); return mp.exp(2j*mp.pi*t/24)*mp.qp(q)
def zfun(s, t):
    if s == 4: h = (eta(2*t)/eta(t))**24; return 256*h/(1 + 64*h)**2
    if s == 3:
        a = mp.nsum(lambda m, n: mp.exp(2j*mp.pi*t)**(m*m + m*n + n*n), [-25, 25], [-25, 25]); c = 3*eta(3*t)**3/eta(t); x = c**3/a**3
    if s == 2:
        q = mp.exp(2j*mp.pi*t); th3 = 1 + 2*mp.nsum(lambda n: q**(n*n), [1, mp.inf])
        x = 16*q*mp.nsum(lambda n: q**(n*(n+1)), [0, mp.inf])**4/th3**4
    return 4*x*(1 - x)
def run_cm():
    for name, s, z, B, A, D, Dr, c, re, y2 in SERIES:
        t0 = tau0(re, y2); zz = zfun(s, t0); sz = mp.sqrt(1 - zz)
        Th = lambda t: F0(s, zfun(s, t))
        d = (1/(2j*mp.pi*Th(t0)*sz))*(2/(2j*mp.im(t0)) + mp.diff(Th, t0)/Th(t0))
        print(f"cm        level {LEVEL[s]}  {name:12s} z(tau0)-z={mp.nstr(abs(zz - mp.mpf(z.numerator)/z.denominator), 3):>8s}  delta={mp.nstr(mp.re(d), 12):>16s}  -A/B={mp.nstr(-mp.mpf(A)/B, 12):>16s}")

def Lchi(D, s): return sum(int(sp.kronecker_symbol(D, k))*mp.zeta(s, mp.mpf(k)/abs(D)) for k in range(1, abs(D)+1))/mp.mpf(abs(D))**s
def inner(x, b):
    S = mp.sinh(2*mp.pi*b); C = mp.cosh(2*mp.pi*b); co = mp.cos(2*mp.pi*x)
    return -(mp.pi*(2*mp.pi*C*b*(C - co) - S*((C - co) + b*2*mp.pi*S))/(b**2*(C - co)**2))/(2*b)
def G(t):
    x, y = mp.re(t), mp.im(t); tot = 2*mp.zeta(4) + mp.pi*mp.zeta(3)/y**3; n = 1
    while True:
        R = inner(n*x, n*y) - mp.pi/(2*(n*y)**3); tot += 2*R
        if abs(R) < mp.mpf(10)**-28: break
        n += 1
    return y**2/(4*mp.pi**2)*tot
def run_genus_and_c():
    for name, s, z, B, A, D, Dr, c, re, y2 in SERIES:
        l = LEVEL[s]; t0 = tau0(re, y2); Dl = G(l*t0) - G(t0)
        Lr = mp.zeta(2) if Dr == 1 else Lchi(Dr, 2)
        W = Dl*mp.pi**2/(Lchi(D, 2)*Lr)
        zf = mp.mpf(z.numerator)/z.denominator
        cf = -mp.mpf(KAPPA[s].numerator)/KAPPA[s].denominator*zf*B*Dl/(mp.sqrt(1 - zf)*Lchi(D, 2))
        print(f"genus/c   level {l}  {name:12s} W={str(mp.identify(W)):>10s}  c(formula)-c={mp.nstr(abs(cf - mp.mpf(c.numerator)/c.denominator), 3)}")

def Lneg(D, p):
    k = p - 2; f = abs(D)
    def bern(j):
        b = sp.bernoulli(j); return Fr(-1, 2) if j == 1 else Fr(int(b.p), int(b.q))
    tot = sum(int(sp.kronecker_symbol(D, a))*sum(sp.binomial(k, j)*bern(j)*Fr(a, f)**(k - j) for j in range(k + 1)) for a in range(1, f + 1))
    return -Fr(f)**(k - 1)*tot/k
def endpoint(D, p):
    x = sp.symbols('x'); f = abs(D); Phi = sp.Poly(sp.cyclotomic_poly(f, x), x, modulus=p)
    red = lambda P: sp.Poly(P, x, modulus=p).rem(Phi); pw = lambda e: red(sp.Poly(x**(e % f), x, modulus=p))
    Gs = red(sum((int(sp.kronecker_symbol(D, a))*sp.Poly(x**a, x, modulus=p) for a in range(1, f + 1)), sp.Poly(0, x, modulus=p)))
    tot = sp.Poly(0, x, modulus=p)
    for a in range(1, f + 1):
        ch = int(sp.kronecker_symbol(D, a))
        if ch == 0: continue
        ell = red(sum((sp.Poly(pow(n*n, -1, p), x, modulus=p)*pw(a*n) for n in range(1, p)), sp.Poly(0, x, modulus=p)))
        den = red(sp.Poly(1, x, modulus=p) - pw(a*p))
        inv = sp.Poly(sp.invert(den.as_expr(), Phi.as_expr(), domain=sp.GF(p)), x, modulus=p)
        tot = red(tot + ch*red(ell*inv))
    L = Lneg(D, p); return red(tot - red(Gs*sp.Poly(modp(L, p), x, modulus=p))).is_zero
def run_endpoint():
    for D in [-3, -4, -7, -8, -11, -15]:
        r = [endpoint(D, p) for p in sp.primerange(17, 60) if D % p]
        print(f"endpoint  chi_{D:<4d} primes={len(r)}  all hold: {all(r)}")

if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'all'
    if what in ('weighted', 'all'): run_weighted()
    if what in ('cm', 'all'): run_cm()
    if what in ('genus', 'cformula', 'all'): run_genus_and_c()
    if what in ('endpoint', 'all'): run_endpoint()
