"""Round 21 for (17,6,72) (E): thm:Sproved in sec/digits.tex.
 (1) exact, N<=12: sum_{m<N}(2m+1)A_m = N^2 sum_{k<N} f_k V_k(N), V_k(N) = prod_{i<=k}(N^2-i^2)/(k!^2(k+1)),
     and = sum_{j<N} [(N+j)!/(j!^2 (N-1-j)!)]^2/(2j+1)  (Prop. Mkernel at u=0).
 mod powers of p, 11<=p<hi:
 (2) sum_{m<p}(2m+1)A_m == p + (7/6)p^4 B  (mod p^5);
 (3) p^2 sigma_p == 1 - (1/3)p^3 B  (mod p^4);   sigma_{p-1} == (7/48) p B  (mod p^2);
 (4) f_{p-1} == 8^{p-1} + (5/8) p^3 B  (mod p^4);
 (5) X = sum_{k<=p-2} (-1)^k H2_k f_k/(k+1) == B/2 (mod p)   [prop:ivproved];
 (6) S_p = sum_{i=1}^{p-1} (-1)^i f_{i-1}/i == q_p(8) - (41/24) p^2 B  (mod p^3).
Usage: python3 s_proof.py hi"""
import os, sys
from fractions import Fraction as Fr
from math import comb, factorial
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from f72_DL_fast import primes, bmod
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 300
ok1 = True
for N in range(1, 13):
    A = [sum(comb(n, j)**2 * comb(n + j, j)**2 for j in range(n + 1)) for n in range(N)]
    f = [sum(comb(k, j)**3 for j in range(k + 1)) for k in range(N)]
    lhs = sum((2 * m + 1) * A[m] for m in range(N))
    V = lambda k: Fr(1, factorial(k)**2 * (k + 1)) * eval('*'.join(['1'] + [str(N * N - i * i) for i in range(1, k + 1)]))
    ok1 &= lhs == N * N * sum(f[k] * V(k) for k in range(N))
    ok1 &= lhs == sum(Fr(factorial(N + j), factorial(j)**2 * factorial(N - 1 - j))**2 / (2 * j + 1) for j in range(N))
print('(1) exact identities, N<=12:', ok1)
ok = [True] * 6; n = 0
for p in primes(11, hi):
    n += 1; B = bmod(p); P5 = p**5; I5 = lambda z: pow(z % P5, -1, P5)
    A = [1, 5]
    for m in range(2, p):
        A.append(((34 * m**3 - 51 * m * m + 27 * m - 5) * A[m - 1] - (m - 1)**3 * A[m - 2]) * I5(m**3) % P5)
    ok[1] &= (sum((2 * m + 1) * A[m] for m in range(p)) - p - 7 * p**4 * B * I5(6)) % P5 == 0
    f = [1, 2]; s = [0, 1]
    for m in range(2, p):
        f.append(((7 * m * (m - 1) + 2) * f[m - 1] + 8 * (m - 1)**2 * f[m - 2]) * I5(m * m) % P5)
        s.append(((7 * m * (m - 1) + 2) * s[m - 1] + 8 * (m - 1)**2 * s[m - 2]) * I5(m * m) % P5)
    P4 = p**4; I4 = lambda z: pow(z % P4, -1, P4)
    p2s = ((7 * p * (p - 1) + 2) * s[p - 1] + 8 * (p - 1)**2 * s[p - 2]) % P4
    ok[2] &= (p2s - 1 + p**3 * B * I4(3)) % P4 == 0 and (s[p - 1] - 7 * p * B * I4(48)) % (p * p) == 0
    ok[3] &= (f[p - 1] - pow(8, p - 1, P4) - 5 * p**3 * B * I4(8)) % P4 == 0
    H2 = 0; X = 0
    for k in range(p - 1):
        if k: H2 += pow(k * k, -1, p)
        X += (-1)**k * H2 * f[k] * pow(k + 1, -1, p)
    ok[4] &= (X - B * pow(2, -1, p)) % p == 0
    Q = p**3; IQ = lambda z: pow(z % Q, -1, Q)
    S = sum((-1)**i * f[i - 1] * IQ(i) for i in range(1, p))
    q8 = (pow(8, p - 1, p**4) - 1) // p
    ok[5] &= (S - q8 + 41 * p * p * B * IQ(24)) % Q == 0
print('at %d primes 11<=p<%d: (2) Apery sum mod p^5: %s; (3) p^2 sigma_p mod p^4 and sigma_{p-1} mod p^2: %s; (4) f_{p-1} mod p^4: %s; (5) X == B/2: %s; (6) S_p mod p^3: %s'
      % (n, hi, ok[1], ok[2], ok[3], ok[4], ok[5]))
