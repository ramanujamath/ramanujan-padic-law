#!/usr/bin/env python3
"""Leg32 at z = -1/4032 (good side (42k+5) C(2k,k)^3 / 4096^k): reduction of the weighted sum
Sigma_p = sum_{k<=n} (42k+5) C(2k,k)^3 4096^-k sum_{j<=k} 16^j/(j^2 C(2j,j)^2),  n = (p-1)/2,
to the single sum  -32 sum_{j<=n} u_j/(j C(2j,j)),  u_j = sum_{s<2j} binom(j-1/2, s)^2   (mod p),
via Guillera's WZ pair (Adv. Appl. Math. 29 (2002), first pair) with a mod-p cutoff (lem:leg4032red).

Also Lemma lem:leg4032red(1): P_{m-1} = 32 m C(2m,m) 16^-m u_m, proved by the certificate
 (a+1) f(a+1,s) - 2(2a+1) f(a,s) = g(a,s+1) - g(a,s),  f = C(a,s)^2,  g = f s^2 (2s-3a-3)/(a+1-s)^2  (check (f)).
 Note: e_j P_{j-1} = 32 u_j/(j C(2j,j)), so the u-form below is Sigma_p == -sum e_j P_{j-1} rewritten.
Checks:
 (a) the WZ identity F(n+1,k)-F(n,k) = G(n,k+1)-G(n,k) as a rational-function identity (sympy), and exactly
     with the Gamma continuation of (1/2)_m for all n<=6, k<=4n+6;
 (b) F(n+1,n)+G(n,n) = a_n/2 and P_{m-1} = 2 sum_{n'<m} G(n',K) - 2 sum_{m<=k<K} F(m,k) exactly, m<=10, K<=16;
 (c) the chain Sigma_p == 2 sum_{j<=k<=n} T(j,k) == 16 (-1)^n sum_j (-1)^j phi(n-j)/(jC(2j,j))
     == 32 sum_j phit(n-j)/(jC(2j,j)) == -32 sum_j u_j/(jC(2j,j))  (mod p), 5 <= p < 300, p != 7;
 (d) phi(L) := sum_{s<=L} C(2L+1,s) C(-L-1,s) = (-1)^L sum_{s<=L} C(L+s,s)^2 exactly, L < 40;
 (e) the target (Remark rem:legclassical(3)) in half-range form:
     3 Sigma_p == 36 H(9/7) - 180 H(4/7) - 132 H(-1) + 144 H(1/7) + 16 H(9/8) - 18 H(8/9),
     H(x) = sum_{m<=n} x^m/m  (found by lattice reduction, checked here).
Output: data/anomalous/outside/leg4032_guillera_reduction.txt
"""
from fractions import Fraction as Fr
from math import comb, factorial as fa
import sys, os

def ph(m):  # (1/2)_m for every integer m (Gamma continuation)
    r = Fr(1)
    if m >= 0:
        for i in range(m): r *= Fr(1, 2) + i
    else:
        for i in range(-m): r /= Fr(1, 2) + m + i
    return r

def bf(n, k):
    # C(2k,k)^2 C(2n,n)^2 C(4n-2k,2n-k)/(C(2n,k) C(n+k,n)), continued in k via (4n-2k)!/(2n-k)! = 4^(2n-k)(1/2)_(2n-k)
    return Fr(comb(2*k, k)**2 * comb(2*n, n)**2 * fa(k)**2 * fa(n), fa(2*n) * fa(n+k)) * Fr(4)**(2*n-k) * ph(2*n-k)
def G(n, k): return Fr((-1)**(n+k), 2**(10*n) * 4**k) * (20*n + 2*k + 3) * bf(n, k)
def F(n, k): return 64 * Fr((-1)**(n+k), 2**(10*n) * 4**k) * Fr(n*n, 4*n - 2*k - 1) * bf(n, k)
def a(n): return Fr((42*n + 5) * comb(2*n, n)**3, 4096**n)
def e(j): return Fr(16**j, j*j*comb(2*j, j)**2)
def T(j, k): return 32 * (-1)**(j+k) * ph(k)**2 * ph(2*j-k-1) / (Fr(16)**j * ph(j) * fa(j+k))
def gc(x, s):
    r = Fr(1)
    for i in range(s): r *= (x - i) / Fr(i + 1)
    return r
def u(j): return sum(gc(Fr(2*j-1, 2), s)**2 for s in range(2*j))
def phi(L): return sum(comb(2*L+1, s) * gc(-L-1, s) for s in range(L+1))
def phit(L): return sum(comb(L+s, s)**2 for s in range(L+1))
def md(x, p):
    assert x.denominator % p != 0, (x, p)
    return x.numerator * pow(x.denominator, -1, p) % p
def H(x, p):
    x = Fr(x); xv = md(x, p); n = (p-1)//2; s = 0; t = 1
    for m in range(1, n+1):
        t = t * xv % p; s = (s + t * pow(m, -1, p)) % p
    return s

out = []
def log(s): print(s); out.append(s)

# (a)
try:
    import sympy as sp
    n_, k_ = sp.symbols('n k')
    h = sp.Rational(1, 2)
    # Guillera's Gamma form U(n,k) = (-1)^(n+k) G(2n-k+1/2) G(k+1/2)^2 G(n+1/2)^3 / (G(n+k+1) G(2n+1)^2); shift ratios:
    rn = -(2*n_-k_+h)*(2*n_-k_+h+1)*(n_+h)**3/((n_+k_+1)*(2*n_+1)**2*(2*n_+2)**2)   # U(n+1,k)/U(n,k)
    rk = -(k_+h)**2/((2*n_-k_-h)*(n_+k_+1))                                            # U(n,k+1)/U(n,k)
    f = lambda nn, kk: 64*nn**2/(4*nn-2*kk-1)
    g = lambda nn, kk: 20*nn+2*kk+3
    res = sp.simplify(f(n_+1, k_)*rn - f(n_, k_) - g(n_, k_+1)*rk + g(n_, k_))
    log("(a) symbolic WZ identity (divided by the kernel), residual: %s" % res)
except ImportError:
    log("(a) sympy not available; symbolic check skipped")
ok = all(F(n+1, k) - F(n, k) == G(n, k+1) - G(n, k) for n in range(7) for k in range(4*n + 7))
log("(a) exact WZ identity, n<=6, k<=4n+6: %s" % ok)
def Up(n, k): return (-1)**(n+k) * ph(2*n-k) * ph(k)**2 * ph(n)**3 / (fa(n+k) * fa(2*n)**2)
log("(a) G = (20n+2k+3) U with U = (-1)^(n+k)(1/2)_(2n-k)(1/2)_k^2(1/2)_n^3/((n+k)!(2n)!^2), n<=8, k<=4n+6: %s"
    % all(G(n, k) == (20*n+2*k+3)*Up(n, k) for n in range(9) for k in range(4*n+7)))
log("(a) e_j F(j,k) = T(j,k), j<=8, k<=3j: %s" % all(e(j)*F(j, k) == T(j, k) for j in range(1, 9) for k in range(3*j+1)))
# (b)
ok1 = all(F(n+1, n) + G(n, n) == a(n) / 2 for n in range(12))
ok2 = all(sum(a(i) for i in range(m)) == 2*sum(G(i, K) for i in range(m)) - 2*sum(F(m, k) for k in range(m, K))
          for m in range(1, 11) for K in range(m, 17))
log("(b) diagonal identity: %s; partial-sum identity: %s" % (ok1, ok2))
# (d)
log("(d) phi(L) = (-1)^L sum C(L+s,s)^2 for L<40: %s" % all(phi(L) == (-1)**L * phit(L) for L in range(40)))
# (f)
h2 = Fr(1, 2)
fC = lambda aa, ss: gc(aa, ss)**2
gC = lambda aa, ss: fC(aa, ss)*ss**2*(2*ss-3*aa-3)/(aa+1-ss)**2
okc = all((aa+1)*fC(aa+1, ss)-2*(2*aa+1)*fC(aa, ss) == gC(aa, ss+1)-gC(aa, ss) for aa in [Fr(k, 2) for k in range(-3, 30, 2)] for ss in range(14))
okb = all(gC(m-h2, 2*m)+(m+h2)*(fC(m+h2, 2*m)+fC(m+h2, 2*m+1)) == Fr((42*m+5)*comb(2*m, m)**2, 8*256**m) for m in range(1, 40))
okp = all(sum(a(i) for i in range(m)) == 32*m*comb(2*m, m)*u(m)/Fr(16)**m for m in range(1, 40))
log("(f) certificate (half-integer a): %s; beta_m (m<40): %s; P_{m-1} = 32 m C(2m,m) u_m/16^m (m<40): %s" % (okc, okb, okp))
try:
    import sympy as sp
    mm = sp.symbols('m', positive=True, integer=True); gg = sp.Symbol('g')
    Cs = lambda A, S: sp.gamma(A+1)/(sp.gamma(S+1)*sp.gamma(A-S+1))
    hh = sp.Rational(1, 2)
    fs = lambda A, S: Cs(A, S)**2
    gs = lambda A, S: fs(A, S)*S**2*(2*S-3*A-3)/(A+1-S)**2
    rr = sp.simplify(sp.gammasimp(sp.combsimp((gs(mm-hh, 2*mm)+(mm+hh)*(fs(mm+hh, 2*mm)+fs(mm+hh, 2*mm+1)))
                                              / ((42*mm+5)*(sp.gamma(2*mm+1)/sp.gamma(mm+1)**2)**2/(8*256**mm)))))
    rr = sp.simplify(rr.subs({sp.gamma(hh-mm): gg/(hh-mm), sp.gamma(-mm-hh): gg/((-mm-hh)*(hh-mm)), sp.gamma(3*hh-mm): gg}))
    log("(f) beta_m / closed form, symbolically: %s" % rr)
except ImportError:
    pass
# (c), (e)
def primes(a, b):
    return [p for p in range(a, b) if all(p % q for q in range(2, int(p**.5) + 1))]
nbad = 0; cnt = 0
for p in primes(5, int(sys.argv[1]) if len(sys.argv) > 1 else 300):
    if p == 7: continue
    n = (p-1)//2
    E = Fr(0); S = Fr(0)
    for k in range(n+1):
        if k: E += e(k)
        S += a(k) * E
    s0 = md(S, p)
    s1 = md(2*sum(T(j, k) for j in range(1, n+1) for k in range(j, n+1)), p)
    s2 = md(2*16*(-1)**n*sum(Fr((-1)**j, j*comb(2*j, j)) * phi(n-j) for j in range(1, n+1)), p)
    s3 = md(32*sum(Fr(phit(n-j), j*comb(2*j, j)) for j in range(1, n+1)), p)
    s4 = md(-32*sum(u(j) / (j*comb(2*j, j)) for j in range(1, n+1)), p)
    tgt = (36*H(Fr(9, 7), p) - 180*H(Fr(4, 7), p) - 132*H(-1, p) + 144*H(Fr(1, 7), p) + 16*H(Fr(9, 8), p) - 18*H(Fr(8, 9), p)) * pow(3, -1, p) % p
    good = (s0 == s1 == s2 == s3 == s4 == tgt)
    cnt += 1; nbad += (not good)
    log("p=%d Sigma_p=%d 2sumT=%d phi-form=%d phit-form=%d u-form=%d target=%d %s" % (p, s0, s1, s2, s3, s4, tgt, "ok" if good else "FAIL"))
log("(c),(e): %d primes, %d failures" % (cnt, nbad))
here = os.path.dirname(os.path.abspath(__file__))
dst = os.path.join(here, '..', 'data', 'anomalous', 'outside', 'leg4032_guillera_reduction.txt')
open(dst, 'w').write("\n".join(out) + "\n")
