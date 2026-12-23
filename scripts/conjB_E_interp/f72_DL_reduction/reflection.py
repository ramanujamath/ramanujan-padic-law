"""(17,6,72), lem:franelrefl and obs:f72Cclosed(a): reflection modulo p for the second Franel solution sigma
(sigma_0=0, sigma_1=1, (n+1)^2 y_{n+1} = (7n^2+7n+2) y_n + 8n^2 y_{n-1}) and the equivalent forms of (a). Checks at 11<=p<hi, mod p:
 (R) (-8)^k sigma_{p-1-k} == sigma_{p-1} f_k - sigma_k for 0<=k<=p-1 (proved in the lemma), and p^2 sigma_p == 1;
 (Z) sigma_{p-1} == 0 (numerical);  (A)  sum_{0<r<p} sigma_r/(r 8^r) == (7/16)B_{p-3}  (= (a));
 (A') sum_{0<=k<=p-2} (-1)^k sigma_k/(k+1) == (7/16)B_{p-3} - q_p(8) sigma_{p-1}  (equivalent to (A) by (R));
 (F)  sum_{0<=k<=p-2} (-1)^k f_k/(k+1) == -q_p(8) (proved: reflection + Sun);
 (M)  sum_{0<r<p} (-1)^r sigma_r/r == -B_{p-3}/2 and sum_{0<r<p} sigma_{r-1}/(r 8^r) == -B_{p-3}/16 (numerical; the lambda=-1 analogue).
Usage: python3 reflection.py hi"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from f72_DL_fast import primes, bmod
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
bad = dict(R=0, p2sig=0, Z=0, A=0, Ap=0, F=0, M1=0, M2=0); n = 0
for p in primes(11, hi):
    n += 1; P2 = p * p
    f = [1, 2]; s = [0, 1]
    for m in range(1, p - 1):
        iv = pow((m + 1) ** 2, -1, p)
        f.append(((7 * m * m + 7 * m + 2) * f[m] + 8 * m * m * f[m - 1]) * iv % p)
        s.append(((7 * m * m + 7 * m + 2) * s[m] + 8 * m * m * s[m - 1]) * iv % p)
    # p^2 sigma_p from the recurrence at n=p-1
    p2s = ((7 * (p - 1) ** 2 + 7 * (p - 1) + 2) * s[p - 1] + 8 * (p - 1) ** 2 * s[p - 2]) % p
    B = bmod(p); q = (pow(8, p - 1, P2) - 1) // p % p; i = lambda z: pow(z % p, -1, p)
    if any((pow(-8, k, p) * s[p - 1 - k] - (s[p - 1] * f[k] - s[k])) % p for k in range(p)): bad['R'] += 1
    if (p2s - 1) % p: bad['p2sig'] += 1
    if s[p - 1] % p: bad['Z'] += 1
    if (sum(s[r] * i(r * pow(8, r, p)) for r in range(1, p)) - 7 * B * i(16)) % p: bad['A'] += 1
    if (sum((-1) ** k * s[k] * i(k + 1) for k in range(p - 1)) - 7 * B * i(16) + q * s[p - 1]) % p: bad['Ap'] += 1
    if (sum((-1) ** k * f[k] * i(k + 1) for k in range(p - 1)) + q) % p: bad['F'] += 1
    if (sum((-1) ** r * s[r] * i(r) for r in range(1, p)) + B * i(2)) % p: bad['M1'] += 1
    if (sum(s[r - 1] * i(r * pow(8, r, p)) for r in range(1, p)) + B * i(16)) % p: bad['M2'] += 1
print('primes 11<=p<%d: %d; failures: %s' % (hi, n, bad))
