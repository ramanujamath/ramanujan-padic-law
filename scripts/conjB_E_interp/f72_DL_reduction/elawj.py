"""Round 31 for (17,6,72) (E): prop:sigmajp, prop:Ajp, cor:Elawj in sec/digits.tex. Notation of elaw2.py.
 (1) sigma-law, 1<=j<p: 8p^2 sigma_{jp} == 8 sigma_j + p^3 B [4 j^3 sigma_{j-1} + sum_l C(j,l)^3 (2j/3 - j l (j-l) b_{j,l} - 2j(2l-j)(H_l-H_{j-l}))] (mod p^4),
     b_{j,l}=H2_l+H2_{j-l}+3(H_l-H_{j-l})^2;
 (2) A-law, 1<=j<=(p-1)/2: p A_{jp} == A_j + d_j p^3 B (mod p^4), d_j = sum_{i<j} e_i, sum_{i<j} c_i^{(j)} e_i = R_j,
     c_i^{(j)} = prod_{t<=i}(1-j^2/t^2), R_j = sum_{i<j} (c_i^{(j)})^2 ((7/3)j^2-(7/6)(2i+1)) + (7/6) j^2 sum_{i<j} c_i^{(j)} g_i;
 (3) chain: from (b)-(d) through Psi_p(jp), (1), (2), f_{mp} (proof of Theorem DL6A at v=0) and Lemma Eblock, the predicted p^3E_{jp}
     equals the v^3 law, for every j <= (p+1)/2 reached without a division by f_i == 0 (mod p).
Usage: python3 elawj.py hi"""
import os, sys
from fractions import Fraction as Fr
from math import comb
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from f72_DL_fast import primes, bmod
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 60
def H(n, s=1): return sum(Fr(1, i**s) for i in range(1, n + 1))
fseq = lambda k: sum(comb(k, j)**3 for j in range(k + 1))
def small(J):
    g = [Fr(1), Fr(-2)]; s = [Fr(0), Fr(1)]
    for k in range(2, J + 1):
        g.append((-(7 * k * k - 7 * k + 2) * g[k - 1] + 8 * (k - 1)**2 * g[k - 2]) / k**2)
        s.append((-(7 * k * k - 7 * k + 2) * s[k - 1] + 8 * (k - 1)**2 * s[k - 2]) / k**2)
    A = [Fr(0)]; S = [Fr(0)]
    for i in range(1, J + 1):
        A.append(A[-1] + g[i - 1] / i); S.append(S[-1] + s[i - 1] / i)
    E = [8 * (s[k] * A[k] - g[k] * S[k]) for k in range(J + 1)]
    sig = [(1 if (k - 1) % 2 == 0 else -1) * s[k] for k in range(J + 1)]          # unsigned sigma
    return g, s, A, S, E, sig
def sigcoef(j, sig):
    t = 4 * j**3 * sig[j - 1]
    for l in range(j + 1):
        b = H(l, 2) + H(j - l, 2) + 3 * (H(l) - H(j - l))**2
        t += comb(j, l)**3 * (Fr(2 * j, 3) - j * l * (j - l) * b - 2 * j * (2 * l - j) * (H(l) - H(j - l)))
    return t / 8
def dvals(J, g):
    e = []; d = [Fr(0)]
    for j in range(1, J + 1):
        c = [Fr(1)]
        for i in range(1, j): c.append(c[-1] * (1 - Fr(j * j, i * i)))
        R = sum(c[i]**2 * (Fr(7, 3) * j * j - Fr(7, 6) * (2 * i + 1)) for i in range(j)) + Fr(7, 6) * j * j * sum(c[i] * g[i] for i in range(j))
        e.append((R - sum(c[i] * e[i] for i in range(j - 1))) / c[j - 1]); d.append(sum(e))
    return d
md = lambda z, Q: z.numerator * pow(z.denominator, -1, Q) % Q
ok1 = ok2 = ok3 = True; n = 0; reached = []
for p in primes(11, hi):
    n += 1; B = bmod(p); Q = p**4
    J = p - 1
    g, s, A, S, E, sig = small(J)
    # actual values by exact recurrence up to (p-1)p is too slow for large p: use exact rationals up to jmax*p
    jmax = min(J, (p + 1) // 2, 7)
    N = jmax * p
    gg = [Fr(1), Fr(-2)]; ss = [Fr(0), Fr(1)]
    for k in range(2, N + 1):
        gg.append((-(7 * k * k - 7 * k + 2) * gg[k - 1] + 8 * (k - 1)**2 * gg[k - 2]) / k**2)
        ss.append((-(7 * k * k - 7 * k + 2) * ss[k - 1] + 8 * (k - 1)**2 * ss[k - 2]) / k**2)
    AA = Fr(0); Aj = {}
    for i in range(1, N + 1):
        AA += gg[i - 1] / i
        if i % p == 0: Aj[i // p] = AA
    d = dvals(jmax, g)
    for j in range(1, jmax + 1):
        sigj = md(p * p * (1 if (j * p - 1) % 2 == 0 else -1) * ss[j * p], Q)
        ok1 &= (8 * sigj - md(8 * sig[j] + p**3 * B * 8 * sigcoef(j, sig), Q)) % Q == 0
        if j <= (p - 1) // 2:
            ok2 &= (md(p * Aj[j], Q) - md(A[j] + d[j] * p**3 * B, Q)) % Q == 0
    # chain prediction
    pA = {0: 0}; p3S = {0: 0}; good = 0
    for j in range(1, jmax + 1):
        sgn = (-1)**(j - 1)
        p2s = md(sgn * (sig[j] + sigcoef(j, sig) * p**3 * B), Q)        # p^2 sigma±_{jp}
        fjp = md((1 - Fr(j**3, 3) * p**3 * B) * fseq(j) + Fr(7, 6) * j**3 * p**3 * B * fseq(j - 1), Q)
        gjp = (-1)**j * fjp % Q
        psi = (pow(pow(8, -1, Q), j * (p - 1), Q) + md(Fr(7, 12) * j * j * p**3 * B + Fr(1, 4) * j**3 * p**3 * B, Q)) % Q
        pred = (8 * p2s * pA[j - 1] - 8 * gjp * p3S[j - 1] - (-1)**j * pow(8, j * p, Q) * psi * pow(j**3, -1, Q)) % Q
        law = md(E[j] + p**3 * B * (-Fr(j**3, 3) * E[j] - Fr(7, 6) * j**3 * E[j - 1] + Fr(14, 9) * (g[j] - (-8)**j)), Q)
        ok3 &= pred == law; good = j
        if j > (p - 1) // 2 or gjp % p == 0: break
        pA[j] = md(A[j] + d[j] * p**3 * B, Q)
        p3S[j] = (p2s * pA[j] - pred * pow(8, -1, Q)) * pow(gjp, -1, Q) % Q
    reached.append((p, good))
print('(1) sigma-law: %s; (2) A-law: %s; (3) chain = v^3 law: %s; at %d primes 11<=p<%d (j checked up to min((p+1)/2,7))' % (ok1, ok2, ok3, n, hi))
print('    (p, last j reached by the chain):', reached)
# (4) the sigma-law and the A-law over the full ranges at p = 17, 19
for p in (17, 19):
    B = bmod(p); Q = p**4; J = p - 1
    g, s, A, S, E, sig = small(J)
    N = J * p
    gg = [Fr(1), Fr(-2)]; ss = [Fr(0), Fr(1)]
    for k in range(2, N + 1):
        gg.append((-(7 * k * k - 7 * k + 2) * gg[k - 1] + 8 * (k - 1)**2 * gg[k - 2]) / k**2)
        ss.append((-(7 * k * k - 7 * k + 2) * ss[k - 1] + 8 * (k - 1)**2 * ss[k - 2]) / k**2)
    AA = Fr(0); Aj = {}
    for i in range(1, N + 1):
        AA += gg[i - 1] / i
        if i % p == 0: Aj[i // p] = AA
    d = dvals((p - 1) // 2, g)
    o1 = all((8 * md(p * p * (1 if (j * p - 1) % 2 == 0 else -1) * ss[j * p], Q) - md(8 * sig[j] + p**3 * B * 8 * sigcoef(j, sig), Q)) % Q == 0 for j in range(1, p))
    o2 = all((md(p * Aj[j], Q) - md(A[j] + d[j] * p**3 * B, Q)) % Q == 0 for j in range(1, (p + 1) // 2))
    print('(4) p=%d: sigma-law for all j<p: %s; A-law for j<=(p-1)/2: %s' % (p, o1, o2))
