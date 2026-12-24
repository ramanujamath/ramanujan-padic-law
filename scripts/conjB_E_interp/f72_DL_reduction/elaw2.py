"""Round 29 for (17,6,72) (E): lem:Eblock and prop:Elaw2 in sec/digits.tex.
g_k=(-1)^k f_k, s_k=(-1)^{k-1} sigma_k (signed second solution), A_x=sum_{i<=x} g_{i-1}/i, S_x=sum_{i<=x} s_{i-1}/i, E_x=8(s_x A_x-g_x S_x).
 (1) exact, p=5,7,11 and p<=x<=3p: E_x = 8(s_x A_{x-p} - g_x S_{x-p}) - (-1)^x 8^x Psi_p(x)/x^3.
 mod p^4, 11<=p<hi, B=B_{p-3}:
 (2) C(2p-1,p-1) == 1-(2/3)p^3B; p^2 sigma_{2p} == 4-(4/3)p^3B; p A_p == 1+(7/3)p^3B; p^3 S_p == -(7/12)p^3B;
 (3) Psi_p(p) == 8^{1-p}+(5/6)p^3B and Psi_p(2p) == 8^{2-2p}+(13/3)p^3B; p^3E_{2p} == -40-52p^3B (the case j=2 of the v^3 law);
 (4) for the remark on j>=3: A_{2p} == -28p^2B (mod p^3).
Usage: python3 elaw2.py hi"""
import os, sys
from fractions import Fraction as Fr
from math import comb
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from f72_DL_fast import primes, bmod
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 120
def seq(N):
    g = [Fr(1), Fr(-2)]; s = [Fr(0), Fr(1)]
    for k in range(2, N + 1):
        g.append((-(7 * k * k - 7 * k + 2) * g[k - 1] + 8 * (k - 1)**2 * g[k - 2]) / k**2)
        s.append((-(7 * k * k - 7 * k + 2) * s[k - 1] + 8 * (k - 1)**2 * s[k - 2]) / k**2)
    A = [Fr(0)]; S = [Fr(0)]
    for i in range(1, N + 1):
        A.append(A[-1] + g[i - 1] / i); S.append(S[-1] + s[i - 1] / i)
    E = [8 * (s[k] * A[k] - g[k] * S[k]) for k in range(N + 1)]
    return g, s, A, S, E
def Psi(p, x):
    w = Fr(-x); y = [Fr(1)]
    for r in range(1, p):
        y.append(((7 * (r + w) * (r + w - 1) + 2) * y[r - 1] + 8 * (r + w - 1)**2 * (y[r - 2] if r >= 2 else 0)) / (r + w)**2)
    return sum(Fr(x, x - r) * Fr(1, 8**r) * y[r] for r in range(p))
if __name__ == "__main__":
    ok1 = True
    for p in (5, 7, 11):
        g, s, A, S, E = seq(3 * p)
        ok1 &= all(E[x] == 8 * (s[x] * A[x - p] - g[x] * S[x - p]) - (-1)**x * Fr(8**x) * Psi(p, x) / x**3 for x in range(p, 3 * p + 1))
    print('(1) exact identity, p=5,7,11, p<=x<=3p:', ok1)
    md = lambda z, Q: z.numerator * pow(z.denominator, -1, Q) % Q
    names = ['binom', 'p2sigma2p', 'pA_p', 'p3S_p', 'Psi(p)', 'Psi(2p)', 'p3E2p', 'A2p']
    ok = dict.fromkeys(names, True); n = 0
    for p in primes(11, hi):
        n += 1; Q = p**4; B = bmod(p); I3 = pow(3, -1, Q); I12 = pow(12, -1, Q); I6 = pow(6, -1, Q)
        g, s, A, S, E = seq(2 * p)
        c = (Q + 1 - 2 * p**3 * B * I3) % Q
        ok['binom'] &= comb(2 * p - 1, p - 1) % Q == c
        ok['p2sigma2p'] &= (md(-p * p * s[2 * p], Q) - 4 + 4 * p**3 * B * I3) % Q == 0
        ok['pA_p'] &= (md(p * A[p], Q) - 1 - 7 * p**3 * B * I3) % Q == 0
        ok['p3S_p'] &= (md(p**3 * S[p], Q) + 7 * p**3 * B * I12) % Q == 0
        ok['Psi(p)'] &= (md(Psi(p, p), Q) - pow(8, (1 - p) % (Q - Q // p), Q) - 5 * p**3 * B * I6) % Q == 0
        i8 = pow(8, -1, Q)
        ok['Psi(2p)'] &= (md(Psi(p, 2 * p), Q) - pow(i8, 2 * p - 2, Q) - 13 * p**3 * B * I3) % Q == 0
        ok['p3E2p'] &= (md(p**3 * E[2 * p], Q) + 40 + 52 * p**3 * B) % Q == 0
        ok['A2p'] &= (md(A[2 * p], p**3) + 28 * p * p * B) % p**3 == 0
    print('(2)-(4) at %d primes 11<=p<%d:' % (n, hi), ', '.join('%s %s' % (k, v) for k, v in ok.items()))

