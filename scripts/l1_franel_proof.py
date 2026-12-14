#!/usr/bin/env python3
"""Checks for the proof of (L1) for (17,6,72) at every p >= 5
(thm:L1franel in notes/proof_sketch/anomalous_series_draft.tex).

Usage: python3 scripts/l1_franel_proof.py [PMAX]   (default 120)

f_n = sum_b C(n,b)^3 (Franel), F'_n = sum_b C(n,b)^3 (H_n - H_b),
q = q_8 = (8^{p-1}-1)/p, q2 = (2^{p-1}-1)/p, A_n = Apery numbers.
Checks, in order:
  (0) the creative-telescoping certificate of lem:franeleps (exact, n < 25);
  (1) A_n = sum_k C(n,k)C(n+k,k) f_k and the closed form of
      sum_{n=k}^{N-1} (2n+1) C(n+k,2k) (exact, small n, N);
  (2) lem:franelrefl (a) mod p^2 and (b) mod p;
  (3) f_{p-1} == 8^{p-1}, f_{2p-1} == 2*64^{p-1} mod p^3;
  (4) the two Apery sums mod p^4 (Zhang, n = 1, 2);
  (5) lem:block: sum_{n=p+1}^{2p-1} (-1)^n f_{n-1}/n == -6 q2 - 15 p q2^2 mod p^2,
      and S_b == -9 q2^2/2 mod p;
  (6) the conclusions (I) mod p^2 and (II') mod p.
"""
import sys
from fractions import Fraction as Fr
from math import comb
from sympy import primerange

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 120

def md(x, m):
    x = Fr(x)
    return x.numerator * pow(x.denominator, -1, m) % m

# (0) certificate: (n+1)^2 s(n+1,b) - (7n^2+7n+2) s(n,b) - 8n^2 s(n-1,b) = G(n,b+1)-G(n,b)
def Gc(n, b):
    P = 4*b**3 - 18*b**2*n - 12*b**2 + 27*b*n**2 + 39*b*n + 12*b - 14*n**3 - 32*n**2 - 22*n - 4
    return Fr(b**3 * P * comb(n+1, b)**3, n * (n+1)**3)
ok = True
for n in range(1, 25):
    for b in range(0, n + 3):
        s = lambda m: comb(m, b)**3 if m >= 0 else 0
        if (n+1)**2*s(n+1) - (7*n*n+7*n+2)*s(n) - 8*n*n*s(n-1) != Gc(n, b+1) - Gc(n, b):
            ok = False
print("(0) certificate:", ok)

# (1) identities
fr = lambda n: sum(comb(n, i)**3 for i in range(n+1))
Ap = lambda n: sum(comb(n, j)**2 * comb(n+j, j)**2 for j in range(n+1))
ok1 = all(Ap(n) == sum(comb(n, k)*comb(n+k, k)*fr(k) for k in range(n+1)) for n in range(30))
ok2 = all(sum((2*m+1)*comb(m+k, 2*k) for m in range(k, N)) * (k+1) == N*(2*k+1)*comb(N+k, 2*k+1)
          for N in range(0, 30) for k in range(0, N+1))
print("(1) Strehl/Barrucand identity:", ok1, " closed form of inner sum:", ok2)

bad = []
for p in primerange(5, PMAX):
    f = [fr(n) for n in range(2*p + 1)]
    H = [Fr(0)]
    for k in range(1, 2*p + 1):
        H.append(H[-1] + Fr(1, k))
    Fp = [sum(comb(r, b)**3 * (H[r] - H[b]) for b in range(r+1)) for r in range(p)]
    q2 = Fr(2**(p-1) - 1, p); q = Fr(8**(p-1) - 1, p)
    c = []
    c.append(all(md((-8)**k*f[p-1-k] - ((1+3*p*q2)*f[k] - 3*p*Fp[k]), p*p) == 0 for k in range(p)))
    c.append(all(md((-8)**k*Fp[p-1-k] - (q2*f[k] - Fp[k]), p) == 0 for k in range(p)))
    c.append((f[p-1] - 8**(p-1)) % p**3 == 0 and (f[2*p-1] - 2*64**(p-1)) % p**3 == 0)
    s1 = sum((2*m+1)*Ap(m) for m in range(p)); s2 = sum((2*m+1)*Ap(m) for m in range(2*p))
    c.append((s1 - p) % p**4 == 0 and (s2 - 16*p) % p**4 == 0)
    B = sum(Fr((-1)**n * f[n-1], n) for n in range(p+1, 2*p))
    Sb = sum((-1)**j * (Fr(f[j-1], j*j) - 3*Fp[j-1]/j) for j in range(1, p))
    c.append(md(B + 6*q2 + 15*p*q2**2, p*p) == 0 and md(Sb + Fr(9, 2)*q2**2, p) == 0)
    T1 = sum(Fr(f[r], r*8**r) for r in range(1, p))
    T2 = sum(Fr(f[r], r*r*8**r) for r in range(1, p))
    TF = sum(Fp[r]/(r*8**r) for r in range(1, p))
    c.append(md(T1 - q + p*q*q/2, p*p) == 0 and md(3*TF - T2 - q*q/2, p) == 0)
    if not all(c):
        bad.append((p, c))
print("(2)-(6) for 5 <= p <", PMAX, ":", "all hold" if not bad else bad)
