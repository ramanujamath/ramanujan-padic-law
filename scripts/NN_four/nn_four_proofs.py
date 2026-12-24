"""Checks for the (N1)/(N2) material for (10,3,9) and L9 (sec/digits.tex, after obs:NNfour).
 (1) reflection identity rho_{N-1}(-N) = 2 N^2 s~_N (four families, N <= 30, exact);
 (2) T_{p-1}(-p) in closed form and rho_{p-1}(-p) == T_{p-1}(-p) mod p^3 (p < 60);
 (3) the single-sum forms (N2') and the u_{p-1} laws, mod p^3 (p < PMAX);
 (4) lemma lem:Unsid (U(n,s) = 2(H_{n+s}-H_{s-1})/(n+2s)) and its four auxiliary sums, exact;
 (5) the three class sums for L9 mod p, the exact identities behind them, and (N1) for L9;
 (6) alpha_p for L9 through A_2 (proof of thm:L9NN1)."""
import sys
from fractions import Fraction as Fr
from math import comb, factorial
sys.path.insert(0, '../d2_four')
from common import primes, md, Lm3, exact_seqs
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

def poch(a, k):
    r = Fr(1)
    for i in range(k): r *= a + i
    return r
def H(n, s=1): return sum(Fr(1, i ** s) for i in range(1, n + 1))

FAMS = {'6A': (7, 2, -8), '1039': (10, 3, 9), 'L5': (11, 3, -1), 'L9': (9, 3, 27)}
def rho(abc, n, v):
    a, b, c = abc
    r = [Fr(1)]
    for k in range(1, n + 1):
        N = k + v
        r.append(((a * (N * N - N) + b) * r[-1] - c * (N - 1) ** 2 * (r[-2] if k >= 2 else 0)) / Fr(N * N))
    return r[n]

# (1)
ok = tot = 0
for nm, abc in FAMS.items():
    u, t = exact_seqs(abc, 32)
    for N in range(1, 31):
        tot += 1; ok += rho(abc, N - 1, -N) == 2 * N * N * t[N]
say('(1) reflection identity rho_{N-1}(-N) = 2N^2 s~_N:', ok, '/', tot)

# (2)
def T1039(n, v):
    s = Fr(0)
    for k in range(n + 1):
        b0 = poch(k + 1 + v, n - k) / factorial(n - k)
        g = poch(1 + 2 * v, 2 * k) / poch(1 + v, k) ** 2
        s += b0 ** 2 * g
    return s
def TL9(n, v):
    s = Fr(0)
    for k in range(0, n + 1, 3):
        S = k // 3
        b0 = poch(k + 1 + v, n - k) / factorial(n - k)
        g = (-1) ** S * poch(1 + v, 3 * S) / poch(1 + Fr(v, 3), S) ** 3
        s += b0 * 3 ** (n - k) * g
    return s
ok = tot = 0
for p in primes(5, 60):
    M = p ** 3
    A = T1039(p - 1, -p); B = comb(2 * p - 1, p - 1) * sum(Fr(p * factorial(j) ** 2, factorial(2 * j + 1)) for j in range(p))
    C = TL9(p - 1, -p); r = p % 3; m = p // 3
    D = 3 ** (p - 1) * sum(Fr(p, 3 * s + r) * poch(Fr(r - p, 3), s) / poch(Fr(3 - p, 3), s) for s in range(m + 1))
    E = 3 ** (p - 1) * sum(poch(Fr(1 - p, 3), s) * poch(Fr(2 - p, 3), s) / poch(Fr(3 - p, 3), s) ** 2 for s in range(m + 1))
    c1 = (md(rho((10, 3, 9), p - 1, -p) - A, M) == 0); c2 = (md(rho((9, 3, 27), p - 1, -p) - C, M) == 0)
    tot += 1; ok += (A == B) and (C == D == E) and c1 and c2
say('(2) closed forms of T_{p-1}(-p) and rho == T mod p^3, 5<=p<60:', ok, '/', tot)

# (3)
res = {'N2_1039': 0, 'N2_L9': 0, 'U_1039': 0, 'U_L9': 0}; tot = 0
for p in primes(7, PMAX):
    M = p ** 3; L, chi = Lm3(p); tgt = (chi + p * p * (3 * L * pow(2, -1, p) % p)) % M
    h = (p - 1) // 2
    # (10,3,9): sum_j p j!^2/(2j+1)!
    S = 0; fj = 1; f2 = 1  # j!, (2j+1)! without the factor p
    for j in range(p):
        if j > 0:
            fj = fj * j % M
            for t in (2 * j, 2 * j + 1):
                f2 = f2 * (t // p if t == p else t) % M
        num = fj * fj % M
        if 2 * j + 1 < p: S += p * num * pow(f2, -1, M)
        else: S += num * pow(f2, -1, M)
    res['N2_1039'] += S % M == tgt
    # L9
    r = p % 3; m = p // 3; S = 0; prod = 1
    for s in range(m + 1):
        if 3 * s + r < p: S += p * prod * pow(3 * s + r, -1, M)
        else: S += prod
        prod = prod * (3 * s + r - p) % M * pow(3 * s + 3 - p, -1, M) % M
    S = S * pow(3, p - 1, M) % M
    res['N2_L9'] += S == tgt
    # u_{p-1} laws: u_{p-1} == chi c^{p-1} (1 + (3/2) chi p^2 L)
    ut = chi * (1 + chi * p * p * (3 * L * pow(2, -1, p) % p)) % M
    U = 0; c2k = 1; bk = 1
    for k in range(p):
        if k > 0:
            c2k = c2k * (2 * k - 1) * 2 % M * pow(k, -1, M) % M
            bk = bk * (p - k) % M * pow(k, -1, M) % M * (-1) % M
        U += bk * bk * c2k
    res['U_1039'] += U % M == ut * pow(9, p - 1, M) % M
    U = 0; ak = 1; bk = 1
    for k in range(m + 1):
        if k > 0:
            ak = ak * (3 * k - 2) * (3 * k - 1) * 3 * k % M * pow(27 * k ** 3, -1, M) % M
            for i in range(3 * k - 2, 3 * k + 1): bk = bk * (i - p) % M * pow(i, -1, M) % M
        U += ak * bk * (-1) ** k * (-1) ** (3 * k)
    U = U * pow(3, p - 1, M) % M
    res['U_L9'] += U == ut * pow(27, p - 1, M) % M
    tot += 1
say('(3) single sums mod p^3, 7<=p<%d (%d primes):' % (PMAX, tot), res)

# (4)
def Uns(n, s):
    return sum(Fr((-1) ** (k - i) * comb(n, k) * comb(s + i, i) ** 2, comb(n, i) * comb(s + k, k) ** 2 * (s + i) ** 2)
               for k in range(n + 1) for i in range(k + 1))
ok = tot = 0
for n in range(0, 13):
    for s in range(1, 13):
        tot += 1; ok += Uns(n, s) == 2 * (H(n + s) - H(s - 1)) / (n + 2 * s)
say('(4) U(n,s) identity, n<=12, 1<=s<=12:', ok, '/', tot)
ok = tot = 0
for n in range(0, 15):
    for j in range(0, n + 1):
        al = sum((-1) ** k * comb(n, k) * comb(k, j) ** 2 for k in range(j, n + 1))
        alp = sum((-1) ** k * comb(n, k) * comb(k, j) ** 2 * H(k - j) for k in range(j, n + 1))
        be = sum(Fr((-1) ** i * comb(j, i) ** 2, comb(n, i)) for i in range(j + 1))
        bep = sum(Fr((-1) ** i * comb(j, i) ** 2, comb(n, i)) * H(j - i) for i in range(j + 1))
        c = al == (-1) ** n * comb(n, j) * comb(j, n - j) and be == Fr(comb(n - j, j), comb(n, j))
        if 2 * j < n: c = c and alp == Fr(-comb(n, j), (n - 2 * j) * comb(n - j, j))
        if 2 * j > n: c = c and bep == Fr((-1) ** n, (n - 2 * j) * comb(n, j) * comb(j, n - j))
        if 2 * j == n: c = c and alp * be == al * bep
        tot += 1; ok += c
say('(4) auxiliary sums alpha, alpha\', beta, beta\', n<=14:', ok, '/', tot)

# (5)
def Dsum(al, be, ga, X, K, i0=0):
    G = [poch(al, k) * poch(be, k) / poch(ga, k) ** 2 for k in range(K + 1)]
    return sum(G[k] / G[i] / Fr(i + X) ** 2 for k in range(K + 1) for i in range(i0, k + 1))
def Tm(m): return Dsum(-m, m + 1, 1, 0, m, 1)
ok = tot = 0
for m in range(1, 31):
    T = Tm(m); tot += 3
    ok += T == H(m, 2) - H(m // 2, 2)
    ok += Dsum(-2 * m, 1, 1 - m, -m, m - 1) == T
    ok += Dsum(1, 1 - m, m + 2, m + 1, m - 1) == Uns(m - 1, m + 1) and Dsum(-m, 1, m + 2, m + 1, m) == Uns(m, m + 1)
say('(5) exact class identities (T(m) formula, (I1)=T(m), class c\' = U), m<=30:', ok, '/', tot)
ok = tot = 0
for p in primes(7, 400):
    L, chi = Lm3(p); m = p // 3; r = p % 3
    e = [Fr(0)] * p
    for j in range(1, p):
        e[j] = ((j - 1) * (j - 2) * (e[j - 3] if j >= 3 else 0) - Fr(1, 3)) / (j * j)
    cls = [md(sum(e[j] for j in range(p) if j % 3 == c), p) for c in range(3)]
    T = H(m, 2) - H(m // 2, 2)
    pred = {0: -T / 27, r: -T / 27, 3 - r: -Fr(2, 27) * (H(p - 1 - m) - H(m)) / p}
    c = all(cls[k] == md(pred[k], p) for k in range(3))
    c = c and md(Fr(2, 27) * (H(p - 1 - m) - H(m)) / p, p) == md(Fr(2, 27) * H(m, 2), p)
    c = c and sum(cls) % p == chi * L % p
    tot += 1; ok += c
say('(5) class sums mod p and (N1) for L9, 7<=p<400:', ok, '/', tot)

# (6) alpha_p for L9
ok = tot = 0
for p in primes(11, 400):
    L, chi = Lm3(p); M3 = p ** 3; M = (p - 1) // 3; Lr = p - 1 - M
    q = (pow(3, p - 1, M3) - 1) // p % (p * p)
    u, t = exact_seqs((9, 3, 27), p + 1)
    alpha = md(2 * (u[p] - 3) / Fr(p * p), p)
    G = [Fr(1)]
    for rr in range(1, p): G.append(G[-1] * Fr((3 * rr - 1) * (3 * rr - 2), 9 * rr * rr))
    A0 = md(sum(G[rr] / rr for rr in range(1, M + 1)), p * p)
    A1 = md(sum(G[rr] / rr * H(3 * rr - 1) for rr in range(1, M + 1)), p)
    A2 = md(sum(G[rr] / rr * H(rr) for rr in range(1, M + 1)), p)
    B0 = md(sum(G[rr] / (rr * p) for rr in range(M + 1, Lr + 1)), p)
    qq = q % p
    c = alpha == 2 * A2 % p == 27 * chi * L % p
    c = c and md(Fr((3 * q - A0) % (p * p), p), p) == md(Fr(3, 2) * qq * qq + B0, p)
    c = c and (A1 + B0) % p == md(A2 + Fr(3, 2) * qq * qq, p)
    c = c and alpha == md(2 * (Fr((3 * q - A0) % (p * p), p) - qq * A0 + A1), p)
    tot += 1; ok += c
say('(6) alpha_p == 2 A_2 == 27 chi L for L9 and the intermediate congruences, 11<=p<400:', ok, '/', tot)

# (7) (10,3,9): variation of parameters for G, the Franel forms of (N1) and (N2)
def franel(N):
    f = [Fr(1), Fr(2)]; sg = [Fr(0), Fr(1)]
    for n in range(2, N):
        for y in (f, sg):
            y.append(((7 * n * n - 7 * n + 2) * y[n - 1] + 8 * (n - 1) ** 2 * y[n - 2]) / (n * n))
    return f, sg
f, sg = franel(40)
G = [Fr(0)]
for n in range(1, 40):
    G.append(((7 * n * n - 7 * n + 2) * G[n - 1] + 8 * (n - 1) ** 2 * (G[n - 2] if n >= 2 else 0) + (-1) ** (n - 1)) / (n * n))
okG = all(G[n] == sg[n] * sum(f[i] / Fr(8) ** i for i in range(n)) - f[n] * sum(sg[i] / Fr(8) ** i for i in range(n)) for n in range(40))
ok = tot = 0
for p in primes(7, 300):
    L, chi = Lm3(p); M = p ** 3
    f, sg = franel(p + 1)
    Gp = [Fr(0)]
    for n in range(1, p):
        Gp.append(((7 * n * n - 7 * n + 2) * Gp[n - 1] + 8 * (n - 1) ** 2 * (Gp[n - 2] if n >= 2 else 0) + (-1) ** (n - 1)) / (n * n))
    alt = md(sum((-1) ** k * Gp[k] for k in range(p)), p)
    conv = md(sum(f[i] * sg[j] / Fr(8) ** (i + j) for i in range(p - 1) for j in range(p - 1 - i)), p)
    c = alt == chi * L % p and alt == (-2 * conv) % p
    c = c and md(p * p * sg[p], M) == 1
    X1 = md(sum(f[i] / Fr(8) ** i for i in range(p)), M); X3 = md(sum(sg[i] / Fr(8) ** i for i in range(p)), p)
    c = c and (X1 - 2 * p * p * X3) % M == (chi + p * p * (3 * L * pow(2, -1, p) % p)) % M
    tot += 1; ok += c
say('(7) G by variation of parameters (n<40):', okG, '; Franel forms of (N1), (N2) and p^2 sigma_p == 1 mod p^3, 7<=p<300:', ok, '/', tot)
open('../../data/anomalous/outside/NN_four.txt', 'w').write('\n'.join(out) + '\n')
