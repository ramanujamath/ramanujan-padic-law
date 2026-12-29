"""Leg54 at 1/8748 (SERIES index 61): the p^4 laws of the two halves of S_p and of T_p.

S_p = sum_{n<p} (17+160n) u_n z^n,  z = 1/8748,  u_n = sum_k (-1)^k 108^(n-k) C(n-1/2, n-k) g_k,  g_k = C(2k,k)(3k)!/k!^3,
so S_p = sum_{k<p} (-1)^k g_k E_p(k),  E_p(k) = sum_{n=k}^{p-1} (17+160n) 108^(n-k) C(n-1/2, n-k) z^n.
T_p = sum_{k<p} (18+162k) g_k w0^k,  w0 = -1/8640  (the good side; T_p/18 truncates the -1/80 series).
Split both k-sums at h = (p-1)/2:  S_p = S_lo + S_hi,  T_p = T_lo + T_hi  (lo: k <= h).

Laws (found by lattice reduction on 45 primes, checked here on all primes 19 <= p < PMAX):
  chi = chi_{-3}(p), chi15 = chi_{-15}(p), q_l = q_p(l) taken mod p^2 in the p^2 term and mod p in the p^3 term,
  Li(x) = sum_{k<p} x^k/k^2 (mod p), L3 = L(3-p, chi_{-3}), L15 = L(3-p, chi_{-15}) (mod p).
  T_lo == chi15 (18p - P2 p^2 - P3 p^3),  T_hi == chi15 (P2 p^2 + P3 p^3) + (9/2) p^3 L15   (mod p^4),
     P2 = (6/5)q2 - (27/5)q3 + 3q5,
     P3 = -(18/5)q2^2 + (27/4)q3^2 - (15/4)q5^2 + (27/5)q2q3 - (3/5)q2q5 + (27/10)q3q5 + (12/5)Li(-2) + 3Li(1/5) - 6Li(-1/5).
  S_lo == chi (17p + A2 p^2 + A3 p^3) - (189/5) p^3 L3,   S_hi == chi (B2 p^2 + B3 p^3) + (42/5) p^3 L3   (mod p^4),
     A2 = -(6/5)q2 + (23/5)q3 - (10/3)q5,   B2 = (4/5)q2 - (27/5)q3 + (10/3)q5,
     A3, B3 as in LAWS below.
So the L-value L(3-p, chi_{-15}) of the good side sits entirely in the upper half T_hi, the two halves of T are
otherwise opposite, and S_p (which has no chi_{-15} L-value) splits into two halves each with a law.
Also (--row3): Row 3 of the main paper, sum (6k+1) C(2k,k)^3 (-1/512)^k, halves at h:
  lo == chi_{-8}(p) p + (1/2)(2/p) p^3 L(3-p,chi_{-4}),  hi == p^3 L(3-p,chi_{-8}) - (1/2)(2/p) p^3 L(3-p,chi_{-4})  (mod p^4).
Usage: python3 scripts/leg54_8748_halves.py [PMAX] [--row3]   (default 700)"""
import sys, os
from fractions import Fraction as Fr
from sympy import primerange, kronecker_symbol as kr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p3dilog import li2
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def tab(d): return {int(a.split()[0]): int(a.split()[1]) for a in open(os.path.join(ROOT, 'data', 'lvals', f'odd_{d}.txt')) if a.split()[1] != 'ERR'}
L15, L3 = tab(-15), tab(-3)
F = Fr
LAWS = {  # name: (character, p^1 const, p^2 {q: coef}, p^3 {monomial: coef}, p^3 L-term)
 'T_lo': ('chi15', 18, {'q2': F(-6, 5), 'q3': F(27, 5), 'q5': F(-3)},
          {'q2^2': F(18, 5), 'q3^2': F(-27, 4), 'q5^2': F(15, 4), 'q2q3': F(-27, 5), 'q2q5': F(3, 5), 'q3q5': F(-27, 10),
           'Li(-2)': F(-12, 5), 'Li(1/5)': F(-3), 'Li(-1/5)': F(6)}, ('L15', 0)),
 'T_hi': ('chi15', 0, {'q2': F(6, 5), 'q3': F(-27, 5), 'q5': F(3)},
          {'q2^2': F(-18, 5), 'q3^2': F(27, 4), 'q5^2': F(-15, 4), 'q2q3': F(27, 5), 'q2q5': F(-3, 5), 'q3q5': F(27, 10),
           'Li(-2)': F(12, 5), 'Li(1/5)': F(3), 'Li(-1/5)': F(-6)}, ('L15', F(9, 2))),
 'S_lo': ('chi', 17, {'q2': F(-6, 5), 'q3': F(23, 5), 'q5': F(-10, 3)},
          {'q2^2': F(119, 45), 'q3^2': F(-119, 20), 'q5^2': F(295, 72), 'q2q3': F(-56, 15), 'q2q5': F(2, 3), 'q3q5': F(-3),
           'Li(-2)': F(-56, 45), 'Li(1/5)': F(-55, 12), 'Li(-1/5)': F(70, 9)}, ('L3', F(-189, 5))),
 'S_hi': ('chi', 0, {'q2': F(4, 5), 'q3': F(-27, 5), 'q5': F(10, 3)},
          {'q2^2': F(-22, 9), 'q3^2': F(27, 4), 'q5^2': F(-295, 72), 'q2q3': F(16, 3), 'q2q5': F(-2, 3), 'q3q5': F(3),
           'Li(-2)': F(74, 45), 'Li(1/5)': F(55, 12), 'Li(-1/5)': F(-70, 9)}, ('L3', F(42, 5))),
}
def md(x, M): x = Fr(x); return x.numerator * pow(x.denominator, -1, M) % M

def halves(p):
    P = p ** 4; h = (p - 1) // 2
    z = md(F(1, 8748), P); w0 = md(F(-1, 8640), P); i2 = md(F(1, 2), P)
    g = [1]
    for k in range(p - 1):
        g.append(g[-1] * (2*k+2) * (2*k+1) * (3*k+3) * (3*k+2) * (3*k+1) * pow((k+1) ** 5, -1, P) % P)
    S = [0, 0]; T = [0, 0]; zk = 1; wk = 1
    for k in range(p):
        c = 1; zn = zk; E = 0
        for n in range(k, p):
            if n > k: c = c * (2*n - 1) * i2 % P * pow(n - k, -1, P) % P * 108 % P; zn = zn * z % P
            E = (E + (17 + 160*n) * c * zn) % P
        s = 0 if k <= h else 1
        S[s] = (S[s] + (-1) ** k * g[k] * E) % P
        T[s] = (T[s] + (18 + 162*k) * g[k] * wk) % P
        zk = zk * z % P; wk = wk * w0 % P
    return {'S_lo': S[0], 'S_hi': S[1], 'T_lo': T[0], 'T_hi': T[1]}

def law(name, p):
    ch, c1, c2, c3, (Ln, cL) = LAWS[name]; P = p ** 4
    e = kr(-3, p) * (kr(5, p) if ch == 'chi15' else 1)
    qq = {l: (pow(l, p - 1, p ** 3) - 1) // p % (p * p) for l in (2, 3, 5)}
    q2 = sum(md(c, p * p) * qq[int(n[1])] for n, c in c2.items()) % (p * p)
    m = {'q2': qq[2], 'q3': qq[3], 'q5': qq[5]}
    m.update({f'q{a}^2': qq[a] ** 2 for a in (2, 3, 5)}); m.update({'q2q3': qq[2] * qq[3], 'q2q5': qq[2] * qq[5], 'q3q5': qq[3] * qq[5]})
    for x in ('-2', '1/5', '-1/5'): m[f'Li({x})'] = li2(Fr(x), p)
    q3 = sum(md(c, p) * m[n] for n, c in c3.items()) % p
    Lv = (L15 if Ln == 'L15' else L3)[p]
    return (e * (c1 * p + q2 * p * p + q3 * p ** 3) + md(cL, p) * Lv * p ** 3) % P

if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    PMAX = int(args[0]) if args else 700
    PS = [p for p in primerange(19, PMAX) if p in L15 and p in L3]
    ok = {k: 0 for k in LAWS}
    for p in PS:
        H = halves(p)
        for k in LAWS: ok[k] += (H[k] - law(k, p)) % p ** 4 == 0
    for k in LAWS: print(f'{k}: {ok[k]}/{len(PS)} primes 19 <= p < {PMAX}')
    if '--row3' in sys.argv:
        L4, L8 = tab(-4), tab(-8); n = ok3 = 0
        for p in primerange(17, 400):
            if p not in L4 or p not in L8: continue
            P = p ** 4; h = (p - 1) // 2; z = md(F(-1, 512), P); a = 1; lo = hi = 0
            for k in range(p):
                t = (6*k + 1) * a % P
                if k <= h: lo = (lo + t) % P
                else: hi = (hi + t) % P
                if k < p - 1: a = a * ((2*k+1) * (2*k+2)) ** 3 * pow((k+1) ** 6, -1, P) * z % P
            e2 = kr(2, p); n += 1
            ok3 += (lo - kr(-8, p) * p - md(F(e2, 2), P) * L4[p] * p ** 3) % P == 0 and (hi - L8[p] * p ** 3 + md(F(e2, 2), P) * L4[p] * p ** 3) % P == 0
        print(f'Row 3 halves: {ok3}/{n} primes 17 <= p < 400')
