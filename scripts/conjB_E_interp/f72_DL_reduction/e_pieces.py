"""Round 25 for (17,6,72) (E): prop:W3 and cor:eR in sec/digits.tex.
 (1) exact, n<=10: sum_{m=1}^n (-1)^m C(n,m)C(n+m,m)/m^s = -2H_n, -2H_n^2, -(4/3)H_n^3 - (2/3)H3_n for s=1,2,3;
 mod p, 11<=p<hi (n=(p-1)/2):
 (2) Strehl + Pfaff-Saalschutz: sum_{k<=p-2} (-1)^k f_k/(k+1+x) == sum_{j<n} (1/(2j+1)) prod_{i<=j}(1+x/i)/prod_{i=j+1}^{2j+1}(1+x/i)
     + sum_{i<n} (-1)^{n+i} C(2n,n)C(n,i)C(n+i,i)/(n+i+1+x), coefficients of x^0, x^1, x^2;
 (3) S = sum_{m<=n} C(n,m)^2/m^3 == (4/3)B + (32/3)q_p(2)^3;
 (4) P = sum_{j<n} t(g^2-e)/2 (t=1/(2j+1), g=2H_j-H_{2j+1}, e=2H2_j-H2_{2j+1}) equals the alternating-MHS combination printed,
     and == (55/48)B + (37/6)q_p(2)^3 by Tauraso's values (checked here numerically too);
 (5) W3 = sum_{k<=p-2}(-1)^k f_k/(k+1)^3 == P - S == -(3/16)B - (9/2)q_p(2)^3;
 (6) W2 = sum_{k<=p-2}(-1)^k H_{k+1} f_k/(k+1) == -a_2;
 (7) Q_p == R_p - q W2 - (iv) - W3 with R_p = sum (-1)^k H_{k+1}(y'_k/(k+1) - f_k/(k+1)^2), and R_p == (13/8)B - 9 q_p(2)^3 (equivalent to (e), not proved).
Usage: python3 e_pieces.py hi"""
import os, sys
from fractions import Fraction as Fr
from collections import defaultdict
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from conditions_fast import sums
from f72_DL_fast import primes, bmod
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 200
Hq = lambda n, s: sum(Fr(1, i**s) for i in range(1, n + 1))
ok1 = all(sum(Fr((-1)**m * comb(n, m) * comb(n + m, m), m) for m in range(1, n + 1)) == -2 * Hq(n, 1) and
          sum(Fr((-1)**m * comb(n, m) * comb(n + m, m), m**2) for m in range(1, n + 1)) == -2 * Hq(n, 1)**2 and
          sum(Fr((-1)**m * comb(n, m) * comb(n + m, m), m**3) for m in range(1, n + 1)) == -Fr(4, 3) * Hq(n, 1)**3 - Fr(2, 3) * Hq(n, 3)
          for n in range(1, 11))
print('(1) exact identities for n<=10:', ok1)
def sgn(a): return 1 if a > 0 else -1
def oplus(a, b): return sgn(a) * sgn(b) * (abs(a) + abs(b))
def stuffle(x, y):
    if not x: return {y: 1}
    if not y: return {x: 1}
    out = defaultdict(int)
    for t, c in stuffle(x[:-1], y).items(): out[t + (x[-1],)] += c
    for t, c in stuffle(x, y[:-1]).items(): out[t + (y[-1],)] += c
    for t, c in stuffle(x[:-1], y[:-1]).items(): out[t + (oplus(x[-1], y[-1]),)] += c
    return dict(out)
def mulpoly(P, Q):
    out = defaultdict(Fr)
    for a, ca in P.items():
        for b, cb in Q.items():
            for t, c in stuffle(a, b).items(): out[t] += ca * cb * c
    return dict(out)
# k = 2j+1:  H_j = H_{k-1} + Hbar_{k-1},  H2_j = 2 H2_{k-1} + 2 Hbar2_{k-1};  g18 = H_{2j} - 2H_j = -H - 2Hbar
g18 = {(1,): Fr(-1), (-1,): Fr(-2)}; one = {(): Fr(1)}
# t(g^2 - e)/2 with g = -g18 - t, e = 3H2 + 4Hbar2 - t^2:  = t g18^2/2 + g18 t^2 + t^3 - (3/2) t H2 - 2 t Hbar2
terms = [(mulpoly(g18, g18), 1, Fr(1, 2)), (g18, 2, Fr(1)), (one, 3, Fr(1)), ({(2,): Fr(1)}, 1, Fr(-3, 2)), ({(-2,): Fr(1)}, 1, Fr(-2))]
Pm = defaultdict(Fr)
for P, s, c in terms:
    for t, ct in P.items():
        Pm[t + (s,)] += c * ct / 2; Pm[t + (-s,)] -= c * ct / 2
Pm = {k: v for k, v in Pm.items() if v}
print('    P =', ' + '.join(f'({v})H{k}' for k, v in sorted(Pm.items())))
# Tauraso's values (q = q_p(2), B = B_{p-3}), Electron. J. Combin. 17 (2010) #R16, Cor. 2.4, 2.5, and depth 1
T = {(3,): (0, 0), (-3,): (0, Fr(-1, 2)), (1, 2): (0, 1), (2, 1): (0, -1), (1, -2): (0, Fr(1, 4)), (2, -1): (0, Fr(1, 4)),
     (-1, 2): (0, Fr(1, 4)), (-2, 1): (0, Fr(1, 4)), (-1, -2): (0, Fr(-3, 4)), (-2, -1): (0, Fr(3, 4)),
     (1, 1, 1): (0, 0), (-1, 1, -1): (0, 0), (1, 1, -1): (Fr(-1, 3), Fr(-7, 24)), (-1, 1, 1): (Fr(-1, 3), Fr(-7, 24)),
     (-1, -1, 1): (1, Fr(7, 8)), (1, -1, -1): (-1, Fr(-7, 8)), (1, -1, 1): (Fr(2, 3), Fr(1, 12)), (-1, -1, -1): (Fr(-4, 3), Fr(-1, 6))}
Pq = sum(v * T[k][0] for k, v in Pm.items()); PB = sum(v * T[k][1] for k, v in Pm.items())
print('    Tauraso evaluation of P: (%s) q^3 + (%s) B' % (Pq, PB))
def Hm(s, p):
    I = lambda z: pow(z % p, -1, p); d = len(s); S = [0] * (d + 1); S[0] = 1
    for k in range(1, p):
        for i in range(d, 0, -1):
            a = s[i - 1]; S[i] = (S[i] + S[i - 1] * (1 if a > 0 or k % 2 == 0 else -1) * I(pow(k, abs(a), p))) % p
    return S[d]
ok = [True] * 8; n_ = 0
fr = lambda v, p: v.numerator * pow(v.denominator, -1, p) % p
for p in primes(11, hi):
    n_ += 1; I = lambda z: pow(z % p, -1, p); n = (p - 1) // 2; B = bmod(p) % p
    q2 = (pow(2, p - 1, p * p) - 1) // p % p; q = 3 * q2 % p
    f = [1, 2]
    for m in range(2, p): f.append(((7 * m * (m - 1) + 2) * f[m - 1] + 8 * (m - 1)**2 * f[m - 2]) * I(m * m) % p)
    Hh = [0] * (2 * p); H2 = [0] * (2 * p)
    for k in range(1, 2 * p - 1):
        if k % p: Hh[k] = (Hh[k - 1] + I(k)) % p; H2[k] = (H2[k - 1] + I(k * k)) % p
    W = [sum((-1)**k * f[k] * pow(-1, m) * I(pow(k + 1, m + 1, p)) for k in range(p - 1)) % p for m in range(3)]
    P1 = [0, 0, 0]; P2 = [0, 0, 0]
    for j in range(n):
        t = I(2 * j + 1); g = (2 * Hh[j] - Hh[2 * j + 1]) % p; e = (2 * H2[j] - H2[2 * j + 1]) % p
        P1[0] += t; P1[1] += t * g; P1[2] += t * (g * g - e) * I(2)
    for i in range(n):
        base = (-1)**(n + i) * comb(2 * n, n) * comb(n, i) * comb(n + i, i); d = n + i + 1
        for m in range(3): P2[m] += base * pow(-1, m) * I(pow(d, m + 1, p))
    ok[1] &= [(P1[m] + P2[m]) % p for m in range(3)] == W
    S = sum(comb(n, m)**2 * I(m**3) for m in range(1, n + 1)) % p
    ok[2] &= (S - 4 * B * I(3) - 32 * q2**3 * I(3)) % p == 0 and (P2[2] + S) % p == 0
    Pv = sum(fr(v, p) * Hm(k, p) for k, v in Pm.items()) % p
    ok[3] &= Pv == P1[2] % p and (Pv - fr(PB, p) * B - fr(Pq, p) * q2**3) % p == 0
    ok[7] &= all((Hm(k, p) - fr(T[k][0], p) * q2**3 - fr(T[k][1], p) * B) % p == 0 for k in T)
    ok[4] &= (W[2] + 3 * B * I(16) + 9 * q2**3 * I(2)) % p == 0
    s = sums(p); A2 = s['A2'] % p
    W2 = sum((-1)**k * Hh[k + 1] * f[k] * I(k + 1) for k in range(p - 1)) % p
    ok[5] &= (W2 + A2) % p == 0
    # (7): y'_k mod p
    def mul(A, C): return [(A[0] * C[0]) % p, (A[0] * C[1] + A[1] * C[0]) % p]
    def inv(A): i0 = I(A[0]); return [i0, (-A[1] * i0 * i0) % p]
    y = [[1, 0]]
    for k in range(1, p - 1):
        X = [k, 1]; X1 = [k - 1, 1]; tt = mul([7 * k % p, 7], X1); tt[0] = (tt[0] + 2) % p
        a_ = mul(tt, y[k - 1]); b_ = mul(mul(X1, X1), y[k - 2] if k >= 2 else [0, 0])
        y.append(mul([(a_[i] + 8 * b_[i]) % p for i in range(2)], inv(mul(X, X))))
    R = sum((-1)**k * Hh[k + 1] * (y[k][1] * I(k + 1) - f[k] * I((k + 1)**2)) for k in range(p - 1)) % p
    Q = sum((-1)**k * (Hh[k + 1] * (y[k][1] * I(k + 1) - f[k] * I((k + 1)**2) - q * f[k] * I(k + 1)) - H2[k + 1] * f[k] * I(k + 1)) for k in range(p - 1)) % p
    iv = sum((-1)**k * H2[k] * f[k] * I(k + 1) for k in range(p - 1)) % p
    ok[6] &= (Q - (R - q * W2 - iv - W[2])) % p == 0 and (R - 13 * B * I(8) + 9 * q2**3) % p == 0
print('at %d primes 11<=p<%d: (2) %s; (3) %s; (4) %s, Tauraso table rechecked %s; (5) %s; (6) %s; (7) %s' % (n_, hi, ok[1], ok[2], ok[3], ok[7], ok[4], ok[5], ok[6]))
