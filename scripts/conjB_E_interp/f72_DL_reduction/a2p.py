"""Round 30 for (17,6,72) (E): prop:A2p and cor:Elaw3 in sec/digits.tex. Notation of elaw2.py.
 mod powers of p, 11<=p<hi, B=B_{p-3}, P_k=prod_{i<=k}(1-4p^2/i^2), H2'_k = sum_{i<=k, p not | i} 1/i^2:
 (1) L(2p)=sum_{m<2p}(2m+1)Apery_m == 16p + (728/3)p^4 B (mod p^5), and L(2p) = 4p^2 sum_{k<2p}(-1)^k f_k P_k/(k+1) exactly;
 (2) p*alpha2 == (7/6)pB, p*beta2 == -(7/3)pB (mod p^2), alpha2=sum_{k<p}(-1)^k f_k H2_k/(k+1), beta2=sum_{p<=k<2p}(-1)^k f_k H2'_k/(k+1);
 (3) A_{2p} == -28 p^2 B (mod p^3);
 (4) for j=3: p^2 sigma_{3p} == 208/9 (mod p), g_{3p} == -56+189p^3B (proof of Theorem DL6A at v=0: f_{mp} == (1-m^3p^3B/3)f_m+(7/6)m^3p^3B f_{m-1}), Psi_p(3p) == 8^{3-3p}+12p^3B, p^3E_{3p} == the v^3 law at j=3 (mod p^4).
Usage: python3 a2p.py hi"""
import os, sys
from fractions import Fraction as Fr
from math import comb
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from f72_DL_fast import primes, bmod
from elaw2 import seq, Psi
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 100
md = lambda z, Q: z.numerator * pow(z.denominator, -1, Q) % Q
ok = dict.fromkeys(['L2p', 'identity', 'alpha2', 'beta2', 'A2p', 'sigma3p', 'g3p', 'Psi3p', 'E3p'], True); n = 0
for p in primes(11, hi):
    n += 1; B = bmod(p); N = 2 * p
    g, s, A, S, E = seq(3 * p)
    f = [abs(x) for x in g]
    ap = [sum(comb(m, j)**2 * comb(m + j, j)**2 for j in range(m + 1)) for m in range(N)]
    L = sum((2 * m + 1) * ap[m] for m in range(N))
    Q5 = p**5
    ok['L2p'] &= (L - 16 * p - 728 * p**4 * B * pow(3, -1, Q5)) % Q5 == 0
    P = [Fr(1)]
    for k in range(1, N): P.append(P[-1] * (1 - Fr(4 * p * p, k * k)))
    ok['identity'] &= L == 4 * p * p * sum((-1)**k * f[k] * P[k] / (k + 1) for k in range(N))
    H2 = [Fr(0)]; H2p = [Fr(0)]
    for i in range(1, N): H2.append(H2[-1] + Fr(1, i * i)); H2p.append(H2p[-1] + (Fr(1, i * i) if i % p else 0))
    a2 = sum((-1)**k * f[k] * H2[k] / (k + 1) for k in range(p))
    b2 = sum((-1)**k * f[k] * H2p[k] / (k + 1) for k in range(p, N))
    Q2 = p * p; i6 = pow(6, -1, Q2); i3 = pow(3, -1, Q2)
    ok['alpha2'] &= (md(p * a2, Q2) - 7 * p * B * i6) % Q2 == 0
    ok['beta2'] &= (md(p * b2, Q2) + 7 * p * B * i3) % Q2 == 0
    ok['A2p'] &= (md(A[N], p**3) + 28 * p * p * B) % p**3 == 0
    ok['sigma3p'] &= (md(p * p * s[3 * p], p) - 208 * pow(9, -1, p)) % p == 0
    Q = p**4
    ok['g3p'] &= (md(g[3 * p], Q) + 56 - 189 * p**3 * B) % Q == 0
    i8 = pow(8, -1, Q)
    ok['Psi3p'] &= (md(Psi(p, 3 * p), Q) - pow(i8, 3 * p - 3, Q) - 12 * p**3 * B) % Q == 0
    law = E[3] + p**3 * B * (-Fr(1, 3) * 27 * E[3] - Fr(7, 6) * 27 * E[2] + Fr(14, 9) * (g[3] + 512))
    ok['E3p'] &= (md(p**3 * E[3 * p], Q) - md(law, Q)) % Q == 0
print('at %d primes 11<=p<%d:' % (n, hi), ', '.join('%s %s' % (k, v) for k, v in ok.items()))
