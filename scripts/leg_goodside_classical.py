"""Leg32/Leg54 good-side sum: classical restatement and exact lemmas (round 25, 2026-12-19).

For the twelve series of prop:legtransport (data indices 53-64) put
    Sigma_p = sum_{k<=(p-1)/2} (a0 + b0 k) g_k w0^k  sum_{j=1}^{k} e_j ,
    g_k = C(2k,k)^3, e_j = 16^j/(j^2 C(2j,j)^2)                (Leg32),
    g_k = C(2k,k)(3k)!/k!^3, e_j = 27^j j!^3/(j^2 (3j)!)       (Leg54),
with (a0,b0) the primitive integer pair proportional to (alpha,beta) of prop:legtransport. Then
    Theta_p = sum_k (alpha+beta k) Y_k w0^k = -(2/lam) mu Sigma_p,   (alpha,beta) = mu (a0,b0),
and Conjecture A for the series is equivalent (prop:legtransport(3), cor:rholeg) to
    Sigma_p == -lam X_p / (8 c eps_p z mu ((1-lam z)/p))  (mod p),   eps_p = chi_{-4}(p) (Leg32), chi_{-3}(p) (Leg54),
with X_p = chi(p) r_p the fitted p^2 coefficient (fit_p2.json / fit_quadsub_all.json).
Part (a) checks this with Sigma_p computed exactly from the definition (Fractions, no recurrence) for p < PMAX.
Part (b) checks the exact lemmas: Y_k = -(2/lam) C(2k,k) K_k with k^2 K_k = r(k-1+a)(k-a)K_{k-1} + r^k
(Hadamard factorization; r = lam/4, a = 1/2 or 1/3), and the mod p Apery form
    g_k == C(n,k) C(N,k) C(N+k,k) lam^k,  e_j == (-1)^j / (j^2 C(N,j) C(N+j,j))   (k, j <= N),
N = (p-1)/2 (Leg32), floor(p/3) (Leg54).
Usage: python3 scripts/leg_goodside_classical.py [PMAX]   (needs sympy)"""
import sys, os, json, math
from fractions import Fraction as Fr
from math import comb, factorial
import sympy as sp
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SER = {53: ('L32', Fr(-1, 192), 1, 4, -3), 54: ('L32', Fr(1, 576), 1, 8, -4), 55: ('L32', Fr(-1, 4032), 1, 8, -7),
       56: ('L54', Fr(-1, 108), 1, 3, -24), 57: ('L54', Fr(1, 300), 1, 32, -3), 58: ('L54', Fr(-1, 1350), 13, 81, -3),
       59: ('L54', Fr(1, 1836), 11, 96, -51), 60: ('L54', Fr(-1, 3267), 2, 15, -15), 61: ('L54', Fr(1, 8748), 17, 160, -3),
       62: ('L54', Fr(1, 110700), 527, 6144, -123), 63: ('L54', Fr(1, 326700), 1427, 18144, -3),
       64: ('L54', Fr(1, 27000108), 87659, 1500000, -267)}
FAM = {'L54': (729, 108, 27, Fr(1, 3)), 'L32': (256, 64, 16, Fr(1, 2))}   # c, lam, r, a
def md(x, p): x = Fr(x); return x.numerator * pow(x.denominator, -1, p) % p
def g(f, k): return comb(2 * k, k) * factorial(3 * k) // factorial(k) ** 3 if f == 'L54' else comb(2 * k, k) ** 3
def h(f, k): return Fr(factorial(3 * k), factorial(k) ** 3) if f == 'L54' else Fr(comb(2 * k, k) ** 2)
def e(f, j): return Fr(FAM[f][2]) ** j / (j * j * h(f, j))
def setup(i):
    f, z, A, B, D = SER[i]; c, lam, r, a = FAM[f]
    w0 = -z / (1 - lam * z); al = A - Fr(lam, 2) * B * w0; be = B * (1 - lam * w0)
    L = math.lcm(al.denominator, be.denominator); a0, b0 = int(al * L), int(be * L); gg = math.gcd(a0, b0)
    a0, b0 = a0 // gg, b0 // gg
    return f, z, A, B, D, c, lam, w0, al, be, a0, b0, al / a0
def Sigma(i, p):
    f, z, A, B, D, c, lam, w0, al, be, a0, b0, mu = setup(i)
    tot = Fr(0); E = Fr(0)
    for k in range((p - 1) // 2 + 1):
        if k: E += e(f, k)
        tot += (a0 + b0 * k) * g(f, k) * w0 ** k * E
    assert tot.denominator % p, 'Sigma_p not p-integral'
    return md(tot, p)
def fq(l, p): return ((pow(l, p - 1, p * p) - 1) // p) % p
def qlog(m, gpoly, p):
    """b with g^{p^2-1} = 1 + p(a + b sqrt m) mod p^2, g = u + v x (x^2 = m), u, v rational; None if not defined"""
    u, v = gpoly; M = p * p
    if Fr(u).denominator % p == 0 or Fr(v).denominator % p == 0: return None
    U = Fr(u).numerator * pow(Fr(u).denominator, -1, M) % M; V = Fr(v).numerator * pow(Fr(v).denominator, -1, M) % M
    def mul(s, t): return ((s[0] * t[0] + m * s[1] * t[1]) % M, (s[0] * t[1] + s[1] * t[0]) % M)
    res, base, ex = (1, 0), (U, V), p * p - 1
    while ex:
        if ex & 1: res = mul(res, base)
        base = mul(base, base); ex >>= 1
    if (res[0] - 1) % p or res[1] % p: return None
    return (res[1] // p) % p
def parse_unit(name):
    # 'unit[3]=x + 2' or 'sunit[17]=1/2*x - 3/2'
    m = int(name[name.index('[') + 1:name.index(']')]); x = sp.Symbol('x')
    P = sp.Poly(sp.sympify(name.split('=')[1]), x)
    return m, (Fr(str(P.coeff_monomial(1))), Fr(str(P.coeff_monomial(x))))
def fits():
    out = {}
    for e_ in json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_p2.json'))):
        if 53 <= e_['i'] <= 64 and e_['status'].split('/')[0] == e_['status'].split('/')[1]:
            out[e_['i']] = {k: Fr(v) for k, v in e_['coef'].items()}
    for e_ in json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_quadsub_all.json'))):
        if 53 <= e_['i'] <= 64 and e_['i'] not in out:
            out[e_['i']] = {k: Fr(v) for k, v in e_['terms'].items()}
    return out
def rp(coef, p):
    tot = 0
    for k, v in coef.items():
        if k[0] == 'q': val = fq(int(k[1:]), p)
        else:
            m, gp = parse_unit(k); val = qlog(m, gp, p)
        if val is None: return None
        tot += md(v, p) * val
    return tot % p
def main():
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 160
    F = fits()
    F[53] = {'unit[3]=x + 2': Fr(1)}     # fit_p2 'b3' = 2+sqrt3
    F[56] = {'unit[2]=x + 1': Fr(3)}     # fit_p2 'b2' = 1+sqrt2 (up to sign, same b)
    print('(a) classical restatement, Sigma_p computed from the definition')
    for i in sorted(SER):
        f, z, A, B, D, c, lam, w0, al, be, a0, b0, mu = setup(i)
        eps = (lambda p: sp.kronecker_symbol(-4, p)) if f == 'L32' else (lambda p: sp.kronecker_symbol(-3, p))
        ok = tot = 0
        for p in sp.primerange(23, PMAX):
            if any(x % p == 0 for x in (z.numerator, z.denominator, (1 - lam * z).numerator, (1 - lam * z).denominator,
                                        al.numerator, al.denominator, be.numerator, a0, b0)): continue
            r = rp(F[i], p)
            if r is None: continue
            X = sp.kronecker_symbol(D, p) * r
            leg = sp.jacobi_symbol(md(1 - lam * z, p), p)
            pred = md(Fr(-lam) / (8 * c * z * mu), p) * X * eps(p) * leg % p
            tot += 1; ok += (Sigma(i, p) == pred)
        K = Fr(-lam) / (8 * c * z * mu)
        print(f'  {i} {f} z={z} w0={w0} term ({a0}+{b0}k): Sigma_p == (-lam/(8cz mu)) eps ((1-lam z)/p) chi_{D}(p) r_p,'
              f' -lam/(8cz mu) = {K}; r_p = {dict((k, str(v)) for k, v in F[i].items())}: {ok}/{tot}', flush=True)
    print('(b) exact lemmas')
    for f, (c, lam, r, a) in FAM.items():
        K = [Fr(0)]; s = Fr(0)
        for k in range(1, 40): s += Fr(r) ** k / (k * k * h(f, k)); K.append(h(f, k) * s)
        rec = all(k * k * K[k] - r * (k - 1 + a) * (k - a) * K[k - 1] == Fr(r) ** k for k in range(1, 40))
        Y = [Fr(0)]; C = Fr(0)
        for k in range(1, 40):
            fk = -Fr(lam) ** (k - 1) * 2 * k * Fr(comb(2 * k, k), 4 ** k)     # -lam^{k-1}(3/2)_{k-1}/(k-1)!
            C += fk / (k ** 3 * g(f, k)); Y.append(g(f, k) * C)
        had = all(Y[k] == -Fr(2, lam) * comb(2 * k, k) * K[k] for k in range(40))
        bad = 0
        for p in sp.primerange(11, 300):
            n = (p - 1) // 2; N = p // 3 if f == 'L54' else n
            for k in range(N + 1):
                if g(f, k) % p != comb(n, k) * comb(N, k) * comb(N + k, k) * pow(lam, k, p) % p: bad += 1
                if k and md(e(f, k), p) != md(Fr((-1) ** k, k * k * comb(N, k) * comb(N + k, k)), p): bad += 1
        print(f'  {f}: K recurrence {rec}, Hadamard factorization {had}, Apery form mismatches for p<300: {bad}')
if __name__ == '__main__':
    main()
