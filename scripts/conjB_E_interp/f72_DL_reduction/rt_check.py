"""Round 35 for (17,6,72) (E): the one-block congruences (R), (T) of thm:Elawall in sec/digits.tex.
r(w), s(w): solutions of the deformed unsigned Franel recurrence
  (n+w)^2 u_n = (7(n+w)(n+w-1)+2) u_{n-1} + 8 (n+w-1)^2 u_{n-2},  n>=1,
with r_{-1}=0, r_0=1 and s_{-1}=1, s_0=0.  Checks, with L=log_p 8^(p-1), eps=p^3 B_{p-3},
c(t)=((t+1)^3+t^3)/3+(7/48)(t+1)(7t^2+7t+2) = 5/8+(37/16)t+(73/24)t^2+(27/16)t^3:
 (R) p^n [w^n] r_{p-1}(w) == 8^(p-1) (L^n/n! + eps c_n)  (mod p^4), n=0..3;
 (T) [w^0],[w^1] s_{p-1} = 0, [w^2] s_{p-1} = 8 sigma_{p-1} == (7/6) p B (mod p^2), [w^3] s_{p-1} == 0 (mod p);
 (O) [x^3] Psi2_p = -8 sum_{0<r<p} sigma_r/(r 8^r) == -(7/2) B (mod p)  (prop:Psi2vals).
Usage: python3 rt_check.py lo hi"""
import os, sys
from fractions import Fraction as Fr
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from f72_DL_fast import primes, bmod
lo, hi = (int(a) for a in sys.argv[1:3]) if len(sys.argv) > 2 else (11, 60)
D = 4
def mul(a, b, Q):
    return [sum(a[i] * b[k - i] for i in range(k + 1)) % Q for k in range(D)]
def lin(c0, c1, Q):  # c0 + c1 w
    return [c0 % Q, c1 % Q] + [0] * (D - 2)
def inv(a, Q):  # a[0] a unit
    i0 = pow(a[0], -1, Q); b = [i0] + [0] * (D - 1)
    for k in range(1, D):
        b[k] = -i0 * sum(a[i] * b[k - i] for i in range(1, k + 1)) % Q
    return b
cs = [Fr(5, 8), Fr(37, 16), Fr(73, 24), Fr(27, 16)]
md = lambda z, Q: z.numerator * pow(z.denominator, -1, Q) % Q
okR = okT = okO = True; n = 0
for p in primes(lo, hi):
    n += 1; Q = p**8; B = bmod(p); Q4 = p**4
    r = [[0] * D, [1] + [0] * (D - 1)]; s = [[1] + [0] * (D - 1), [0] * D]
    for k in range(1, p):
        a2 = mul(lin(k, 1, Q), lin(k, 1, Q), Q); ia = inv(a2, Q)
        P = [(7 * x) % Q for x in mul(lin(k, 1, Q), lin(k - 1, 1, Q), Q)]; P[0] = (P[0] + 2) % Q
        C = [(8 * x) % Q for x in mul(lin(k - 1, 1, Q), lin(k - 1, 1, Q), Q)]
        r.append(mul(ia, [(x + y) % Q for x, y in zip(mul(P, r[-1], Q), mul(C, r[-2], Q))], Q))
        s.append(mul(ia, [(x + y) % Q for x, y in zip(mul(P, s[-1], Q), mul(C, s[-2], Q))], Q))
    R, S = r[-1], s[-1]
    sg = [0, 1]
    for k in range(2, p):
        sg.append(((7 * k * k - 7 * k + 2) * sg[-1] + 8 * (k - 1)**2 * sg[-2]) * pow(k * k, -1, p) % p)
    okO &= (sum(sg[k] * pow(k * pow(8, k, p), -1, p) for k in range(1, p)) - 7 * B * pow(16, -1, p)) % p == 0
    u = (pow(8, p - 1, p**10) - 1); Lg = sum(Fr((-1)**(k - 1) * u**k, k) for k in range(1, 12))
    e8 = pow(8, p - 1, Q4); eps = p**3 * B
    fact = [1, 1, 2, 6]
    for m in range(D):
        okR &= (p**m * R[m] - e8 * (md(Lg**m / fact[m], Q4) + md(eps * cs[m], Q4))) % Q4 == 0
    okT &= S[0] % Q4 == 0 and S[1] % Q4 == 0 and (S[2] - md(Fr(7, 6) * p * B, p * p)) % (p * p) == 0 and S[3] % p == 0
print('(R) at %d primes %d<=p<%d: %s;  (T): %s;  (O): %s' % (n, lo, hi, okR, okT, okO))
