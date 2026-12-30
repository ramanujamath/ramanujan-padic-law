"""(C_hi) modulo p at 1/8748: checks for Remark rem:leg8748Chi (round 1).

Sigma = sum_{n<h} (11+18n) b_n (-1/80)^n,  b_n = (5/6)_n (7/6)_n n!/(3/2)_n^3 = A(n+1/2)/A(1/2),  h=(p-1)/2.
Checks, at all primes 19 <= p < PMAX (default 400), in exact arithmetic mod p:
 (1) target: Sigma == -48 q_p(2) + 216 q_p(3) - 120 q_p(5) = -40 P_2  (mod p);
 (2) b_n == 0 (mod p) for (p-1)/6 <= n < h, and for n <= m: b_n == C(m,n) C(m+n+1,n) / C(h-1,n)^3 with
     m = (p-5)/6 (p = 5 mod 6), m = (p-7)/6 (p = 1 mod 6), and h-1 = 3m+1, resp. 3m+2;
 (3) the contiguity relation in the free parameter a (route (a) of the brief): for
     S0(a) = sum_{n<h} tau_n(a), tau_n(a) = (a)_n (2-a)_n n!/(3/2)_n^3 z^n, z = -1/80 (so Sigma's terms are tau_n(5/6)),
       sum_{j=0}^3 c_j(a) S0(a+j) == 10(2a+1)  (mod p),
       c_0 = -5(a-1)(a+1)(2a-1)^2, c_1 = a^2(61a^2+61a-5), c_2 = -(a+1)^2(61a^2+61a-5), c_3 = 5a(a+2)(2a+3)^2,
     at every residue a with D(h) = (h+1-a)(h-a)(h-1-a) != 0 and a not in {0,1} (Pochhammers taken in F_p);
 (5) in F_p[t]: Y = sum_{n<h} b_n t^n satisfies L_{1/2} Y = 1/8 with L_{1/2} = (th+1/2)^3 - t(th+1)(th+5/6)(th+7/6),
     th = t d/dt; Y_0 = sum_{k<p} A(k) t^k satisfies L Y_0 = 0, L = th^3 - t(th+1/2)(th+1/3)(th+2/3), so t^h Y_0 solves
     L_{1/2} y = 0; and (11+18 th)(t^h Y_0) at t = z equals 2 z^h (1+9th)Y_0(z) == T_p/9 == 0 (mod p);
 (6) symbolically: the homogeneous recurrence of (3) is, up to the gauge 1/(a-1), the symmetric square of the Legendre
     recurrence in degree nu = a-3/2 at x with x^2 = 81/80 = 1-z: for any solution F of
     (a+1/2) F(a+2) = 2a x F(a+1) - (a-1/2) F(a), y(a) = F(a)^2/(a-1) satisfies sum_j c_j(a) y(a+j) = 0;
     the Legendre recurrence has no hypergeometric solution (rsolve_hyper on its rational gauge form);
 (4) symbolically (sympy): the Zeilberger certificate G(n) = 80a(a^2-1)(2a+1)(n+1/2)^3 tau_n(a)/((n+1-a)(n-a)(n-1-a))
     of (3), G(0) = -10(2a+1); the characteristic polynomial (r-1)(20r^2-41r+20) of the recurrence (roots 1, 5/4, 4/5);
     no hypergeometric solution (sympy rsolve_hyper); the order 3 is minimal (no relation of order 1 or 2 with a
     certificate of this shape, searched in scratch with numerator degree <= 7).
"""
import sys
from sympy import primerange, symbols, rf, Rational, together, numer, expand, Poly, factor, simplify, sqrt, solve
from math import comb

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400

def q(a, p): return ((pow(a, p - 1, p * p) - 1) // p) % p
def inv(x, p): return pow(x % p, p - 2, p)

def bseq(p):
    h = (p - 1) // 2; b = [1]
    for n in range(h - 1):
        b.append(b[-1] * (6 * n + 5) * (6 * n + 7) * (n + 1) * 8 % p * inv(36 * (2 * n + 3) ** 3, p) % p)
    return b

def S01(a, p):
    """S0(a), S1(a) mod p; a in F_p. Returns None if a pole (2n+3 = 0 never for n<h-1 ... ) occurs."""
    h = (p - 1) // 2; z = (-inv(80, p)) % p
    t = 1; s0 = s1 = 0
    for n in range(h):
        s0 = (s0 + t) % p; s1 = (s1 + n * t) % p
        t = t * (a + n) % p * (2 - a + n) % p * (n + 1) % p * z % p * 8 % p * inv((2 * n + 3) ** 3, p) % p
    return s0, s1

def check_prime(p):
    h = (p - 1) // 2; z = (-inv(80, p)) % p
    b = bseq(p)
    Sig = sum((11 + 18 * n) * b[n] * pow(z, n, p) for n in range(h)) % p
    ok1 = Sig == (-48 * q(2, p) + 216 * q(3, p) - 120 * q(5, p)) % p
    m = (p - 5) // 6 if p % 6 == 5 else (p - 7) // 6
    n0 = (p - 1 + 5) // 6  # ceil((p-1)/6)
    ok2 = all(b[n] == 0 for n in range(n0, h)) and h - 1 == (3 * m + 1 if p % 6 == 5 else 3 * m + 2)
    ok2 = ok2 and all(b[n] == comb(m, n) * comb(m + n + 1, n) * inv(comb(h - 1, n) ** 3, p) % p for n in range(m + 1))
    ok3 = True; tested = 0
    S = [S01(a, p)[0] for a in range(p)]
    for a in range(p):
        if (h + 1 - a) * (h - a) * (h - 1 - a) % p == 0 or a in (0, 1): continue
        c = [-5 * (a - 1) * (a + 1) * (2 * a - 1) ** 2, a * a * (61 * a * a + 61 * a - 5),
             -(a + 1) ** 2 * (61 * a * a + 61 * a - 5), 5 * a * (a + 2) * (2 * a + 3) ** 2]
        tested += 1
        if (sum(c[j] * S[(a + j) % p] for j in range(4)) - 10 * (2 * a + 1)) % p: ok3 = False
    # (5)
    def Lop(coef, shifts):  # apply (th+s0)^3 - t (th+s1)(th+s2)(th+s3) to polynomial coef list, shifts mod p
        s0, s1, s2, s3 = shifts; N = len(coef) + 1; out = [0] * N
        for k, ck in enumerate(coef):
            out[k] = (out[k] + (k + s0) ** 3 * ck) % p
            out[k + 1] = (out[k + 1] - (k + s1) * (k + s2) * (k + s3) * ck) % p
        return out
    i2, i3, i6 = inv(2, p), inv(3, p), inv(6, p)
    LY = Lop(b, (i2, 1, 5 * i6, 7 * i6))
    ok5 = LY[0] == inv(8, p) and all(c == 0 for c in LY[1:])
    A = [1]
    for k in range(p - 1):
        A.append(A[-1] * (2 * k + 1) * (3 * k + 1) * (3 * k + 2) % p * inv(18 * (k + 1) ** 3, p) % p)
    LY0 = Lop(A, (0, i2, i3, 2 * i3))
    ok5 = ok5 and all(c == 0 for c in LY0[:p]) and all(A[k] == 0 for k in range(h + 1, p))
    W = [0] * h + A[:h + 1]  # t^h Y_0
    ok5 = ok5 and all(c == 0 for c in Lop(W, (i2, 1, 5 * i6, 7 * i6))[:p])  # (terms of degree >= p are t^p-multiples)
    val = sum((11 + 18 * k) * W[k] * pow(z, k, p) for k in range(len(W))) % p
    ok5 = ok5 and val == 0
    return ok1, ok2, ok3 and ok5, tested

def symbolic():
    n, a, r = symbols('n a r')
    z = Rational(-1, 80)
    rho = (a + n) * (2 - a + n) * (n + 1) * z / (n + Rational(3, 2)) ** 3
    c = [-5*(a - 1)*(a + 1)*(2*a - 1)**2, a**2*(61*a**2 + 61*a - 5), -(a + 1)**2*(61*a**2 + 61*a - 5), 5*a*(a + 2)*(2*a + 3)**2]
    ratio = lambda j: rf(a + n, j) * rf(2 - a - j, j) / (rf(a, j) * rf(2 - a - j + n, j))  # tau_n(a+j)/tau_n(a)
    R = lambda m: 80*a*(a**2 - 1)*(2*a + 1) * (m + Rational(1, 2)) ** 3 / ((m + 1 - a) * (m - a) * (m - 1 - a))
    expr = together(sum(c[j] * ratio(j) for j in range(4)) - (R(n + 1) * rho - R(n)))
    okc = simplify(expr) == 0
    G0 = simplify(R(0) * 1)
    lead = [Poly(cj, a).LC() for cj in c]
    charpoly = factor(sum(lead[j] * r ** j for j in range(4)))
    from sympy.solvers.recurr import rsolve_hyper
    hyp = rsolve_hyper([expand(cj) for cj in c], 0, a)
    # (6) symmetric square of the Legendre recurrence
    x, v0, v1 = symbols('x v0 v1')
    Al = lambda t: 2*t*x/(t + Rational(1, 2)); Bl = lambda t: -(t - Rational(1, 2))/(t + Rational(1, 2))
    V = [v0, v1]; V.append(Al(a)*V[1] + Bl(a)*V[0]); V.append(Al(a + 1)*V[2] + Bl(a + 1)*V[1])
    tot = numer(together(sum(c[j]*V[j]**2/(a + j - 1) for j in range(4))))
    tot = Poly(expand(tot), x)
    red = sum(co * (Rational(81, 80) ** (k // 2)) * (x if k % 2 else 1) for (k,), co in tot.terms())
    oksym = simplify(red) == 0
    hypL = rsolve_hyper([5*(2*a - 1)**2, -81*a*(a - 1), 81*a*(a - 1)], 0, a)
    return okc, G0, charpoly, hyp, oksym, hypL

if __name__ == '__main__':
    okc, G0, charpoly, hyp, oksym, hypL = symbolic()
    print('Zeilberger certificate of (3) (rational identity in n, a):', okc, '  G(0) =', G0)
    print('characteristic polynomial:', charpoly, '  hypergeometric solutions (rsolve_hyper):', hyp)
    print('(6) F^2/(a-1) solves the homogeneous recurrence for every Legendre-recurrence solution F (x^2=81/80):', oksym,
          '  hypergeometric solutions of the Legendre recurrence (gauge form 81a(a-1)(v(a+2)-v(a+1))+5(2a-1)^2 v(a)=0):', hypL)
    tot = 0; bad = []
    for p in primerange(19, PMAX):
        ok1, ok2, ok3, t = check_prime(p)
        tot += 1
        if not (ok1 and ok2 and ok3): bad.append((p, ok1, ok2, ok3))
        print(p, 'target', ok1, 'short-range/binomial form', ok2, 'relation (3) at', t, 'values of a, and (5):', ok3)
    print(f'{tot} primes 19<=p<{PMAX}; failures: {bad}')
