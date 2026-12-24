"""Round 20 for (17,6,72) (E): lem:Psirefl and prop:PsiN1 in sec/digits.tex.
 (1) exact, p=11,13: Psi_p(x) = 8^{1-x} x^3 sum_{x-p<i<=x} (-1)^i/i (f_x sigma_{i-1} - sigma_x f_{i-1}) at x=p,2p,3p,
     where Psi_p(x) = sum_{r<p} x/(x-r) 8^{-r} rho6A_r(-x) evaluated at the integer x.
 (2) mod p^3, 11<=p<hi: f_{p-1} == 8^{p-1}, sigma_{p-1} == 0 (mod p), p^2 sigma_p == 1.
 (3) mod p^3, 11<=p<hi: S = sum_{i=1}^{p-1} (-1)^i f_{i-1}/i == q_p(8) - (41/24) p^2 B_{p-3}   (not proved).
 (5) exact, p=11,13: Psi_p(2p) = 8^{1-p} p [Z_p(p) A - rho_p(p) A'], A = sum_{r<p}(-1)^r rho_r(p)/(p+1+r), A' the same with Z,
     where Z is the deformed solution with Z_0=0, Z_{-1}=1; and Psi_p(-p) is unchanged by the continuation p^2 sigma_{p+r} = p^2 sigma_p rho_r(p) + p^2 sigma_{p-1} Z_r(p).
 (4) mod p^3, 11<=p<hi: a_0 + p(a_2 - a_1) == -8^{1-p} S - (9/8) p^2 B + (9/2) p^2 q_p(2)^3, given (d)
     (the identity of prop:PsiN1(3), checked with the one-block sums of thm:f72DLred).
Usage: python3 psi_reflect.py hi"""
import os, sys
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from conditions_fast import sums
from f72_DL_fast import primes, bmod
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 300
def franel(n):
    f = [Fr(1), Fr(2)]; s = [Fr(0), Fr(1)]
    for m in range(2, n + 1):
        f.append(((7 * m * (m - 1) + 2) * f[m - 1] + 8 * (m - 1)**2 * f[m - 2]) / m**2)
        s.append(((7 * m * (m - 1) + 2) * s[m - 1] + 8 * (m - 1)**2 * s[m - 2]) / m**2)
    return f, s
def ydef(w, n):
    y = [Fr(1)]
    for k in range(1, n + 1):
        y.append(((7 * (k + w) * (k + w - 1) + 2) * y[k - 1] + 8 * (k + w - 1)**2 * (y[k - 2] if k >= 2 else 0)) / (k + w)**2)
    return y
ok1 = True
for p in (11, 13):
    for N in (1, 2, 3):
        x = N * p; y = ydef(Fr(-x), p - 1); f, s = franel(x)
        Psi = sum(Fr(x, x - r) * y[r] / 8**r for r in range(p))
        ok1 &= Psi == Fr(x**3, 8**(x - 1)) * sum(Fr((-1)**i, i) * (f[x] * s[i - 1] - s[x] * f[i - 1]) for i in range(x - p + 1, x + 1))
print('(1) exact reflection formula at x=p,2p,3p, p=11,13:', ok1)
def zdef(w, n):
    z = [Fr(0)]
    for k in range(1, n + 1):
        z.append(((7 * (k + w) * (k + w - 1) + 2) * z[k - 1] + 8 * (k + w - 1)**2 * (z[k - 2] if k >= 2 else 1)) / (k + w)**2)
    return z
ok5 = True
for p in (11, 13):
    x = 2 * p; y = ydef(Fr(-x), p - 1); Psi = sum(Fr(x, x - r) * y[r] / 8**r for r in range(p))
    yp = ydef(Fr(p), p); zp = zdef(Fr(p), p)
    A = sum(Fr((-1)**r, p + 1 + r) * yp[r] for r in range(p)); A2 = sum(Fr((-1)**r, p + 1 + r) * zp[r] for r in range(p))
    ok5 &= Psi == Fr(p, 8**(p - 1)) * (zp[p] * A - yp[p] * A2)
    f, s_ = franel(2 * p)
    ok5 &= all(p * p * s_[p + r] == p * p * s_[p] * yp[r] + p * p * s_[p - 1] * zp[r] for r in range(p))
print('(5) exact formula for Psi_p(2p) and the continuation of sigma past p, p=11,13:', ok5)
ok2 = ok3 = ok4 = True; n = 0
for p in primes(11, hi):
    n += 1; Q = p**3; I = lambda z: pow(z % Q, -1, Q)
    f = [1, 2]; s = [0, 1]
    for m in range(2, p):
        f.append(((7 * m * (m - 1) + 2) * f[m - 1] + 8 * (m - 1)**2 * f[m - 2]) * I(m * m) % Q)
        s.append(((7 * m * (m - 1) + 2) * s[m - 1] + 8 * (m - 1)**2 * s[m - 2]) * I(m * m) % Q)
    p2s = ((7 * p * (p - 1) + 2) * s[p - 1] + 8 * (p - 1)**2 * s[p - 2]) % Q
    ok2 &= (f[p - 1] - pow(8, p - 1, Q)) % Q == 0 and s[p - 1] % p == 0 and p2s % Q == 1
    B = bmod(p); S = sum((-1)**i * f[i - 1] * I(i) for i in range(1, p)) % Q
    q8 = (pow(8, p - 1, p**4) - 1) // p
    ok3 &= (S - q8 + 41 * p * p * B * I(24)) % Q == 0
    d = sums(p); q2 = (pow(2, p - 1, p**4) - 1) // p
    lhs = (d['A0'] + p * (d['A2'] - d['A1'])) % Q
    rhs = (-I(pow(8, p - 1, Q)) * S - 9 * p * p * B * I(8) + 9 * p * p * q2**3 * I(2)) % Q
    ok4 &= lhs == rhs
print('(2) f_{p-1}==8^{p-1} mod p^3, sigma_{p-1}==0 mod p, p^2 sigma_p==1 mod p^3, at %d primes 11<=p<%d:' % (n, hi), ok2)
print('(3) S == q_p(8) - (41/24) p^2 B mod p^3:', ok3)
print('(4) a_0 + p(a_2-a_1) == -8^{1-p} S - (9/8)p^2 B + (9/2)p^2 q_p(2)^3 mod p^3:', ok4)
