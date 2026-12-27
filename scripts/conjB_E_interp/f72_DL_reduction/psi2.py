"""Round 35 for (17,6,72) (E): lem:Psi2refl, thm:Elawall in sec/digits.tex.
Psi2_p(x) = sum_{r<p} x/(x-r) 8^{-r} Z_r(-x), Z the solution of the deformed (unsigned) Franel recurrence with Z_0=0, Z_{-1}=1.
 (1) exact, p=5,7 and p<=x<=3p: Psi2_p(x) = 64 x^3 8^{-x} (-1)^(x-1) (g_{x-1}(S_x-S_{x-p}) - s_{x-1}(A_x-A_{x-p})), signed notation;
 (2) mod p^4, 11<=p<hi, all 1<=j<p: Psi2_p(jp) == -(7/2) j^3 p^3 B_{p-3};
 (3) mod p^4, same range: f_{jp-1} == 8^{j(p-1)}(f_{j-1}(1+j^3 eps/3) + (7/48) j^3 eps f_j) and the same law for p^2 sigma_{jp-1} (eps=p^3B).
Usage: python3 psi2.py hi"""
import os, sys
from fractions import Fraction as Fr
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from f72_DL_fast import primes, bmod
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 30
def Zdef(x, R):
    w = Fr(-x); Z = {-1: Fr(1), 0: Fr(0)}
    for r in range(1, R):
        Z[r] = ((7 * (r + w) * (r + w - 1) + 2) * Z[r - 1] + 8 * (r + w - 1)**2 * Z[r - 2]) / (r + w)**2
    return Z
def Psi2(p, x):
    Z = Zdef(x, p)
    return sum(Fr(x, x - r) * Fr(1, 8**r) * Z[r] for r in range(p))
def seq(N):
    g = [Fr(1), Fr(-2)]; s = [Fr(0), Fr(1)]
    for k in range(2, N + 1):
        g.append((-(7 * k * k - 7 * k + 2) * g[k - 1] + 8 * (k - 1)**2 * g[k - 2]) / k**2)
        s.append((-(7 * k * k - 7 * k + 2) * s[k - 1] + 8 * (k - 1)**2 * s[k - 2]) / k**2)
    A = [Fr(0)]; S = [Fr(0)]
    for i in range(1, N + 1): A.append(A[-1] + g[i - 1] / i); S.append(S[-1] + s[i - 1] / i)
    return g, s, A, S
ok1 = True
for p in (5, 7):
    g, s, A, S = seq(3 * p)
    ok1 &= all(Psi2(p, x) == 64 * x**3 * Fr(1, 8**x) * (-1)**(x - 1) * (g[x - 1] * (S[x] - S[x - p]) - s[x - 1] * (A[x] - A[x - p])) for x in range(p, 3 * p + 1))
print('(1) exact block formula, p=5,7, p<=x<=3p:', ok1)
md = lambda z, Q: z.numerator * pow(z.denominator, -1, Q) % Q
ok2 = ok3 = True; n = 0
for p in primes(11, hi):
    n += 1; B = bmod(p); Q = p**4; eps = p**3 * B
    N = (p - 1) * p
    f = [1, 2]; sg = [Fr(0), Fr(1)]
    for k in range(2, N + 1):
        f.append(((7 * k * k - 7 * k + 2) * f[k - 1] + 8 * (k - 1)**2 * f[k - 2]) // (k * k))
        sg.append(((7 * k * k - 7 * k + 2) * sg[k - 1] + 8 * (k - 1)**2 * sg[k - 2]) / (k * k))
    for j in range(1, p):
        ok2 &= (md(Psi2(p, j * p), Q) + md(Fr(7, 2) * j**3 * eps, Q)) % Q == 0
        e8 = pow(8, j * (p - 1), Q)
        for y in (lambda m: Fr(f[m]), lambda m: sg[m]):
            pass
        lawf = e8 * md(Fr(f[j - 1]) * (1 + Fr(j**3, 3) * eps) + Fr(7, 48) * j**3 * eps * f[j], Q) % Q
        laws = e8 * md(sg[j - 1] * (1 + Fr(j**3, 3) * eps) + Fr(7, 48) * j**3 * eps * sg[j], Q) % Q
        ok3 &= f[j * p - 1] % Q == lawf and md(p * p * sg[j * p - 1], Q) == laws
print('(2) Psi2(jp) == -(7/2) j^3 eps, all j<p: %s; (3) laws for f_{jp-1}, p^2 sigma_{jp-1}, all j<p: %s; at %d primes 11<=p<%d' % (ok2, ok3, n, hi))
