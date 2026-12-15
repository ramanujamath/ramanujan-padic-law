"""Binomial interpolations of the deformed Zagier sequence rho_n(v) modulo v^3,
and the deformed Lucas congruence (L1_v) proved from them.

Checks, in exact arithmetic:
 (a) the Zeilberger certificates R(n,k) for 6A, (10,3,9), L5, symbolically:
     sum_i c_i(n) F(n+i,k) = R(n,k+1)F(n,k+1) - R(n,k)F(n,k)   (as rational functions);
 (b) the interpolations, n <= NMAX:
     (10,3,9): rho_n(v) = sum_k C(n+v,k+v)^2 C(2k+2v,k+v) / C(2v,v)          mod v^3
     6A:       rho_n(v) = (4 T_n^(1/2)(v) - T_n^(0)(v))/3,
               T^(lam)_n(v) = sum_k [C(n+v,k+lam v)/C(v,lam v)]^3                mod v^3
               (T^(lam) - rho = kappa(lam) v^2 s~_n, kappa(lam)=4-12 lam(1-lam))
     L5:       T_n(v) = sum_k C(n+v,k+v)^2 C(n+k+2v,k+v)/C(2v,v) = rho_n(v) + 2 v^2 s~_n mod v^3
     with s~ the companion solution (s~_0=0, s~_1=1) of Zagier's recurrence;
 (c) the digit congruences for the interpolating sums, all orders in v up to v^2:
     T_{mp}(pv) == T_m(v) + (m+v)^2 (u_p-u_1) T_{m-1}(v) (mod p^3), 1<=m<p;
 (d) for L5, the companion congruence p^2 s~_{mp} == s~_m (mod p^3) used for the v^2 part.
Usage: python3 scripts/deformed_lucas_binomial.py [NMAX] [PMAX]
"""
import sys
from fractions import Fraction as Fr
import sympy as sp

V = 3
def mul(a, b):
    c = [Fr(0)] * V
    for i in range(V):
        for j in range(V - i):
            c[i + j] += a[i] * b[j]
    return c
def inv(a):
    b = [Fr(0)] * V; b[0] = 1 / a[0]
    for t in range(1, V):
        b[t] = -sum(a[i] * b[t - i] for i in range(1, t + 1)) / a[0]
    return b
def lin(c0, c1): return [Fr(c0), Fr(c1)] + [Fr(0)] * (V - 2)
def prod(lst):
    r = [Fr(1)] + [Fr(0)] * (V - 1)
    for x in lst: r = mul(r, x)
    return r
def gam(n, c):
    """Gamma(1+n+c v)/Gamma(1+c v) = prod_{i<=n}(i+c v), n>=0"""
    return prod([lin(i, c) for i in range(1, n + 1)])
def binom_g(top, ct, bot, cb):
    """C(top+ct v, bot+cb v) / C(ct v, cb v), 0<=bot<=top"""
    return mul(gam(top, ct), inv(mul(gam(bot, cb), gam(top - bot, ct - cb))))
def sub_pv(s, p):  # s(v) -> s(pv)
    return [s[i] * p**i for i in range(V)]

def rho(a, b, c, N):
    r = [[Fr(0)] * V, [Fr(1)] + [Fr(0)] * (V - 1)]
    for n in range(1, N + 1):
        t1 = mul([Fr(a*n*n - a*n + b), Fr(2*a*n - a), Fr(a)], r[-1])
        t2 = mul([Fr(c*(n-1)**2), Fr(2*c*(n-1)), Fr(c)], r[-2])
        r.append(mul([t1[i] - t2[i] for i in range(V)], inv([Fr(n*n), Fr(2*n), Fr(1)])))
    return r[1:]
def zag(a, b, c, N, init):
    s = [Fr(init[0]), Fr(init[1])]
    for n in range(2, N + 1):
        s.append(((a*n*n - a*n + b)*s[-1] - c*(n-1)**2*s[-2]) / Fr(n*n))
    return s

def T_1039(n):
    return [sum(mul(mul(binom_g(n,1,k,1), binom_g(n,1,k,1)), binom_g(2*k,2,k,1))[i] for k in range(n+1)) for i in range(V)]
def T_6A(n, lam):
    return [sum(prod([binom_g(n,1,k,lam)]*3)[i] for k in range(n+1)) for i in range(V)]
def rho_6A(n):
    a, b = T_6A(n, Fr(1,2)), T_6A(n, Fr(0))
    return [(4*a[i] - b[i]) / 3 for i in range(V)]
def T_L5(n):
    return [sum(mul(mul(binom_g(n,1,k,1), binom_g(n,1,k,1)), binom_g(n+k,2,k,1))[i] for k in range(n+1)) for i in range(V)]

FAM = {'6A': (7, 2, -8), '1039': (10, 3, 9), 'L5': (11, 3, -1)}

def check_certificates():
    n, k = sp.symbols('n k')
    B = sp.binomial
    data = {
      '6A':  (B(n,k)**3, -k**3*(4*k**3 - 18*k**2*n - 12*k**2 + 27*k*n**2 + 39*k*n + 12*k - 14*n**3 - 32*n**2 - 22*n - 4)/(n*(k - n - 1)**3)),
      '1039': (B(n,k)**2*B(2*k,k), k**3*(3*k - 4*n - 4)/(k - n - 1)**2),
      'L5':  (B(n,k)**2*B(n+k,k), k**3*(k**2 + 6*k*n + k - 11*n**2 - 15*n - 4)/((k + n)*(k - n - 1)**2)),
    }
    out = {}
    for name, (F, R) in data.items():
        a, b, c = FAM[name]
        lhs = (n+1)**2*sp.combsimp(F.subs(n, n+1)/F) - (a*(n+1)**2 - a*(n+1) + b) + c*n**2*sp.combsimp(F.subs(n, n-1)/F)
        rhs = R.subs(k, k+1)*sp.combsimp(F.subs(k, k+1)/F) - R
        out[name] = sp.simplify(sp.together(lhs - rhs)) == 0
    return out

def val(x, p):
    if x == 0: return 99
    v = 0; a, d = x.numerator, x.denominator
    while a % p == 0: a //= p; v += 1
    while d % p == 0: d //= p; v -= 1
    return v

def main():
    NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    PMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 30
    print('(a) certificates:', check_certificates())
    # (b) interpolations
    res = {}
    for name, (a, b, c) in FAM.items():
        r = rho(a, b, c, NMAX); s = zag(a, b, c, NMAX, (0, 1))
        bad = 0
        for nn in range(NMAX + 1):
            if name == '1039': ok = T_1039(nn) == r[nn]
            elif name == '6A':
                ok = rho_6A(nn) == r[nn] and T_6A(nn, Fr(1,2))[2] - r[nn][2] == s[nn] \
                     and T_6A(nn, Fr(0))[2] - r[nn][2] == 4*s[nn]
            else:
                t = T_L5(nn); ok = t[:2] == r[nn][:2] and t[2] - r[nn][2] == 2*s[nn]
            bad += not ok
        res[name] = bad
    print('(b) interpolation failures, n <=', NMAX, ':', res)
    # (c),(d) digit congruences
    primes = [q for q in range(5, PMAX + 1) if all(q % d for d in range(2, q))]
    tot = fail = 0
    for name, (a, b, c) in FAM.items():
        for p in primes:
            if c % p == 0: continue
            u = zag(a, b, c, p + 1, (1, b)); D = u[p] - u[1]
            Ms = [m for m in (1, 2, 3) if m < p]
            if name == '6A': Tfun = [lambda nn: T_6A(nn, Fr(1,2)), lambda nn: T_6A(nn, Fr(0)), rho_6A]
            elif name == '1039': Tfun = [T_1039]
            else: Tfun = [T_L5]
            for f in Tfun:
                for m in Ms:
                    lhs = sub_pv(f(m*p), p); tm = f(m); tm1 = f(m-1)
                    rhs = [tm[i] + mul(mul(lin(m,1), lin(m,1)), [D*x for x in tm1])[i] for i in range(V)]
                    tot += 1
                    if any(val(lhs[i] - rhs[i], p) < 3 for i in range(V)): fail += 1
            if name == 'L5':
                s = zag(a, b, c, 3*p + 1, (0, 1))
                for m in Ms:
                    tot += 1
                    if val(p*p*s[m*p] - s[m], p) < 3: fail += 1
    print('(c),(d) digit congruences: checks', tot, 'failures', fail)

if __name__ == '__main__':
    main()
