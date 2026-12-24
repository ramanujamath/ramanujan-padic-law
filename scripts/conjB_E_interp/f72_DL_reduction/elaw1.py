"""Round 28 for (17,6,72) (E): prop:Elaw1 in sec/digits.tex.
E_k: E_0=0, k^2E_k+(7k^2-7k+2)E_{k-1}-8(k-1)^2E_{k-2}=(-1)^{k-1}8^k/k; g_k=(-1)^k f_k and sigma (sigma_0=0, sigma_1=1) the signed 6A solutions.
 (1) exact, k<=15: E_k = 8(sigma_k A_k - g_k S_k), A_k = sum_{i<=k} g_{i-1}/i, S_k = sum_{i<=k} sigma_{i-1}/i; Casoratian p^2(sigma_p g_{p-1} - g_p sigma_{p-1}) = 8^{p-1}.
 mod p^4, 11<=p<hi:
 (2) p^3 E_p == 8 + (20/3) p^3 B_{p-3}, and the three inputs: p^2 sigma_p == 1 - p^3 B/3, A_{p-1} == -q_p(8) + (41/24)p^2 B (mod p^3), S_{p-1} == -(7/16)B (mod p).
Usage: python3 elaw1.py hi"""
import os, sys
from fractions import Fraction as Fr
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from f72_DL_fast import primes, bmod
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 200
def seqs(n):
    g = [Fr(1), Fr(-2)]; s = [Fr(0), Fr(1)]; E = [Fr(0)]
    for k in range(2, n + 1):
        g.append((-(7 * k * k - 7 * k + 2) * g[k - 1] + 8 * (k - 1)**2 * g[k - 2]) / k**2)
        s.append((-(7 * k * k - 7 * k + 2) * s[k - 1] + 8 * (k - 1)**2 * s[k - 2]) / k**2)
    for k in range(1, n + 1):
        E.append((Fr((-1)**(k - 1) * 8**k, k) - (7 * k * k - 7 * k + 2) * E[k - 1] + 8 * (k - 1)**2 * (E[k - 2] if k >= 2 else 0)) / k**2)
    return g, s, E
g, s, E = seqs(15)
ok1 = all(E[k] == 8 * (s[k] * sum(g[i - 1] / i for i in range(1, k + 1)) - g[k] * sum(s[i - 1] / i for i in range(1, k + 1))) for k in range(16))
print('(1) variation of constants, k<=15:', ok1)
ok = [True] * 4; n = 0
for p in primes(11, hi):
    n += 1; P = p**5; I = lambda z: pow(z % P, -1, P); P4 = p**4; B = bmod(p)
    # mod p^5 for indices < p, then the p-th terms by the recurrence (k^2 = p^2)
    gm = [1, (-2) % P]; sm = [0, 1]; Em = [0]
    for k in range(2, p):
        gm.append((-(7 * k * k - 7 * k + 2) * gm[k - 1] + 8 * (k - 1)**2 * gm[k - 2]) * I(k * k) % P)
        sm.append((-(7 * k * k - 7 * k + 2) * sm[k - 1] + 8 * (k - 1)**2 * sm[k - 2]) * I(k * k) % P)
    for k in range(1, p):
        Em.append(((-1)**(k - 1) * pow(8, k, P) * I(k) - (7 * k * k - 7 * k + 2) * Em[k - 1] + 8 * (k - 1)**2 * (Em[k - 2] if k >= 2 else 0)) * I(k * k) % P)
    p2s = (-(7 * p * p - 7 * p + 2) * sm[p - 1] + 8 * (p - 1)**2 * sm[p - 2]) % P
    # p^2 E_p = (-1)^{p-1} 8^p/p - ... : p^3 E_p = p*(p^2 E_p)
    # p^2 E_p = 8^p/p - (7p^2-7p+2)E_{p-1} + 8(p-1)^2 E_{p-2}, so
    p3E = (pow(8, p, P) - p * ((7 * p * p - 7 * p + 2) * Em[p - 1] - 8 * (p - 1)**2 * Em[p - 2])) % P4
    ok[0] &= (p3E - 8 - 20 * p**3 * B * pow(3, -1, P4)) % P4 == 0
    ok[1] &= (p2s - 1 + p**3 * B * pow(3, -1, P4)) % P4 == 0
    Q = p**3; A = sum(gm[i - 1] * pow(i, -1, Q) for i in range(1, p)) % Q
    q8 = (pow(8, p - 1, p**4) - 1) // p
    ok[2] &= (A + q8 - 41 * p * p * B * pow(24, -1, Q)) % Q == 0
    S = sum(sm[i - 1] * pow(i, -1, p) for i in range(1, p)) % p
    ok[3] &= (S + 7 * B * pow(16, -1, p)) % p == 0
print('(2) at %d primes 11<=p<%d: p^3E_p: %s; p^2 sigma_p: %s; A_{p-1}: %s; S_{p-1}: %s' % (n, hi, ok[0], ok[1], ok[2], ok[3]))
