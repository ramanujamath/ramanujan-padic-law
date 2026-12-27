"""Round 37 for (17,6,72) (E): thm:bproved in sec/digits.tex. q2=q_p(2), q=q_p(8), B=B_{p-3}.
 (1) alpha_2=[w^2]y_{p-1}(w) == sum_k(-1)^k((9/2)H_k^2+(1/2)H2_k) - (3/2)p sum_k(-1)^k(9H_k^3-H_kH2_k) - pB  (mod p^2);
 (2) sum_k(-1)^k(4H_k^3+H_kH2_k) == -4q2^3-(3/2)B (mod p)  [Tauraso's H(1,1,-1)];  so alpha_2 == q^2/2+(73/24)pB (mod p^2);
 (3) R3=[u^3] sum_{j<p}[(1+2u)_{p+j}/((1+u)_j^2(p-1-j)!)]^2/(2j+1+2u) == 20pB (mod p^2);
 (4) R3 == 2lam1+3p lam2-7pX+2alpha_2-4pB+p M3 (mod p^2), M3=[w^3]M_{p-1} == (9/2)q2^3+(51/16)B (mod p);
 (5) lam1 == -q^2/2+p(q^3/6+(199/48)B) (mod p^2), hence (b): sum_{0<k<p} f_k/(k 8^k) == (1/p)log_p 8^(p-1) (mod p^3).
Usage: python3 b_proof.py hi"""
import os, sys
from fractions import Fraction as Fr
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from f72_DL_fast import primes, bmod
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 60
md = lambda z, Q: z.numerator * pow(z.denominator, -1, Q) % Q
D = 4
def mul(a, b): return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(D)]
def lin(c0, c1): return [Fr(c0), Fr(c1)] + [Fr(0)] * (D - 2)
def inv(a):
    b = [1 / a[0]] + [Fr(0)] * (D - 1)
    for k in range(1, D): b[k] = -b[0] * sum(a[i] * b[k - i] for i in range(1, k + 1))
    return b
def poch(c, uco, n):
    r = lin(1, 0)
    for i in range(n): r = mul(r, lin(c + i, uco))
    return r
ok = [True] * 5; n = 0
for p in primes(11, hi):
    n += 1; Q = p * p; B = bmod(p)
    q2 = Fr(pow(2, p - 1) - 1, p); q = Fr(pow(8, p - 1) - 1, p)
    H = [Fr(0)]; H2 = [Fr(0)]
    for k in range(1, p): H.append(H[-1] + Fr(1, k)); H2.append(H2[-1] + Fr(1, k * k))
    y = [[Fr(0)] * D, lin(1, 0)]
    for k in range(1, p):
        a = inv(mul(lin(k, 1), lin(k, 1)))
        P = [7 * x for x in mul(lin(k, 1), lin(k - 1, 1))]; P[0] += 2
        C = [8 * x for x in mul(lin(k - 1, 1), lin(k - 1, 1))]
        y.append(mul(a, [s + t for s, t in zip(mul(P, y[-1]), mul(C, y[-2]))]))
    y = y[1:]
    a2 = y[p - 1][2]
    formula = sum((-1)**k * (Fr(9, 2) * H[k]**2 + H2[k] / 2) for k in range(p)) - Fr(3, 2) * p * sum((-1)**k * (9 * H[k]**3 - H[k] * H2[k]) for k in range(p)) - p * B
    ok[0] &= md(a2 - formula, Q) == 0
    ok[1] &= md(sum((-1)**k * (4 * H[k]**3 + H[k] * H2[k]) for k in range(p)) + 4 * q2**3 + Fr(3, 2) * B, p) == 0 and md(a2 - q * q / 2 - Fr(73, 24) * p * B, Q) == 0
    R = [Fr(0)] * D
    for j in range(p):
        fac = 1
        for i in range(1, p - j): fac *= i
        t = mul(poch(1, 2, p + j), inv(mul(poch(1, 1, j), poch(1, 1, j)))); t = [x / fac for x in t]
        R = [s + x for s, x in zip(R, mul(mul(t, t), inv(lin(2 * j + 1, 2))))]
    ok[2] &= md(R[3] - 20 * p * B, Q) == 0
    lam = [Fr(0)] * D
    for k in range(p - 1): lam = [s + (-1)**k * t for s, t in zip(lam, mul(y[k], inv(lin(k + 1, 1))))]
    X = sum((-1)**k * H2[k] * y[k][0] / (k + 1) for k in range(p - 1))
    M3 = Fr(9, 2) * q2**3 + Fr(51, 16) * B
    ok[3] &= md(R[3] - (2 * lam[1] + 3 * p * lam[2] - 7 * p * X + 2 * a2 - 4 * p * B + p * M3), Q) == 0
    L = sum(Fr((-1)**(m - 1) * (p * q)**m, m) for m in range(1, 8)) / p
    S1 = sum(Fr(y[k][0], k * 8**k) for k in range(1, p))
    ok[4] &= md(lam[1] + q * q / 2 - p * (q**3 / 6 + Fr(199, 48) * B), Q) == 0 and md(S1 - L, p**3) == 0
print('b_proof.py at %d primes 11<=p<%d: (1) %s (2) %s (3) %s (4) %s (5) %s' % (n, hi, *ok))
