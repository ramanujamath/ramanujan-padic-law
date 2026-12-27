"""Round 36 for (17,6,72) (E): prop:breduce in sec/digits.tex.  phi_k(e)=sum_{b<=k} binom(k+e,b)^3,
U(e)=sum_{k<=p-2} (-1)^k phi_k(e)/(k+1+e) = u0+u1 e+u2 e^2+..., q=q_p(8), L=(1/p)log_p 8^(p-1), B=B_{p-3}.
 (1) (-8)^k f_{p-1-k} == 8^(p-1) phi_k(-p) - 6 p^2 sigma_k  (mod p^3), 0<=k<=p-1;
 (2) (-8)^k sigma_{p-1-k} == -sigma_k (mod p) and sum_{k<=p-2}(-1)^k sigma_k/(k+1) == (7/16)B (mod p);
 (3) sum_{0<r<p} f_r/(r 8^r) == -U(-p) + (21/8) p^2 B (mod p^3);
 (4) u0 == -q+(41/24)p^2B (mod p^3), u1 == -q^2/2 (mod p), and (b) <=> (u1+q^2/2)/p - u2 == q^3/3-(11/12)B (mod p);
     numerically also u1 == -q^2/2+p(q^3/6+(199/48)B) (mod p^2), u2 == -q^3/6+(81/16)B (mod p).
Usage: python3 b_reduce.py hi"""
import os, sys
from fractions import Fraction as Fr
from math import comb
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from f72_DL_fast import primes, bmod
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 60
md = lambda z, Q: z.numerator * pow(z.denominator, -1, Q) % Q
D = 3
def smul(a, b): return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(D)]
ok = [True] * 6; n = 0
for p in primes(11, hi):
    n += 1; Q = p**3; B = bmod(p)
    f = [1, 2]
    for m in range(2, p + 1): f.append(((7 * m * m - 7 * m + 2) * f[-1] + 8 * (m - 1)**2 * f[-2]) // (m * m))
    sg = [Fr(0), Fr(1)]
    for m in range(2, p): sg.append(((7 * m * m - 7 * m + 2) * sg[-1] + 8 * (m - 1)**2 * sg[-2]) / (m * m))
    U = [Fr(0)] * D; phis = []
    for k in range(p):
        ph = [Fr(0)] * D
        for b in range(k + 1):
            s = [Fr(comb(k, b)), Fr(0), Fr(0)]
            for j in range(k - b + 1, k + 1): s = smul(s, [Fr(1), Fr(1, j), Fr(0)])
            ph = [x + y for x, y in zip(ph, smul(smul(s, s), s))]
        phis.append(ph)
        if k <= p - 2:
            t = smul(ph, [Fr(1, k + 1), Fr(-1, (k + 1)**2), Fr(1, (k + 1)**3)])
            U = [x + (-1)**k * y for x, y in zip(U, t)]
    E = pow(8, p - 1, Q)
    phim = [ph[0] - p * ph[1] + p * p * ph[2] for ph in phis]
    ok[0] &= all(((-8)**k * f[p - 1 - k] - md(E * phim[k] - 6 * p * p * sg[k], Q)) % Q == 0 for k in range(p))
    T2 = sum((-1)**k * sg[k] / (k + 1) for k in range(p - 1))
    ok[1] &= all(md((-8)**k * sg[p - 1 - k] + sg[k], p) == 0 for k in range(p)) and md(T2 - Fr(7, 16) * B, p) == 0
    S1 = sum(Fr(f[r], r * 8**r) for r in range(1, p))
    Um = U[0] - p * U[1] + p * p * U[2]
    ok[2] &= md(S1 + Um - Fr(21, 8) * p * p * B, Q) == 0
    q = Fr(pow(8, p - 1) - 1, p)
    ok[3] &= md(U[0] + q - Fr(41, 24) * p * p * B, Q) == 0 and md(U[1] + q * q / 2, p) == 0
    L = sum(Fr((-1)**(m - 1) * (p * q)**m, m) for m in range(1, 8)) / p
    lhs = (U[1] + q * q / 2) / p - U[2]; rhs = q**3 / 3 - Fr(11, 12) * B
    ok[4] &= (md(S1 - L, Q) == 0) == (md(lhs - rhs, p) == 0) and md(lhs - rhs, p) == 0
    ok[5] &= md(U[1] + q * q / 2 - p * (q**3 / 6 + Fr(199, 48) * B), p * p) == 0 and md(U[2] + q**3 / 6 - Fr(81, 16) * B, p) == 0
print('b_reduce.py at %d primes 11<=p<%d: (1) %s (2) %s (3) %s (4) %s, (b) and its reduced form %s; fitted u1,u2 %s' % (n, hi, *ok))
