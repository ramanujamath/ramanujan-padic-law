"""(N1), (N2) for Leg32 and Leg54 through a Pfaff form of the companion (sec/digits.tex, lem:legpfaffs, thm:legNN,
thm:legT1five).

(1) Exact: s_n = binom(2n,n) r^(n-1)/2 * sum_{k<=n} mu_k^2 nu_{n-k} G_k for n < 40, where (a,r) = (1/2,16) (Leg32),
    (1/3,27) (Leg54), mu_k=(a)_k/k!, nu_k=(1-a)_k/k!, G_k = sum_{i<k} 1/(mu_i (i+a)^2), and s_n is the companion
    (s_0=0, s_1=1, C-family recurrence).
(2) The operator form of Pfaff's transformation, D_{a,a}[(1-x)^(-a) k(x/(x-1))] = (1-x)^(-a) (D_{a,1-a}k)(x/(x-1)),
    D_{a,c} = theta^2 - x(theta+a)(theta+c), symbolically in a (needs sympy; skipped if sympy is missing).
(3) Modulo p, resp. p^3, for 5 <= p < PMAX: the sum of thm:legNN(1) equals X_m + X_m'; p^2 Sigma_p equals
    chi(1 + 2pP + p^2(2P^2 + (1+e-e^2)S + e^2 X_m + (1-e) X_m')); (N1) s_{p-1}/p == -chi L/2; (N2) p^2 s_p == chi + (b/2) p^2 L.
(4) The T_1 law of thm:legT1five (with the factor chi(p) on the L-value) for the five rational-W series at the split
    and at the inert primes 11 <= p < PMAX.
Usage: python3 leg_NN_pfaff.py [PMAX]  (default 300)
"""
import sys
from fractions import Fraction as Fr
from math import comb

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 300
FAM = {'Leg32': (Fr(1, 2), 16, (32, 12, 256), -4), 'Leg54': (Fr(1, 3), 27, (54, 21, 729), -3)}
out = []


def primes(lo, hi):
    return [q for q in range(lo, hi) if q > 1 and all(q % r for r in range(2, int(q ** .5) + 1))]


def md(x, M):
    return x.numerator * pow(x.denominator, -1, M) % M


def Hs(n, k):
    return sum(Fr(1, i ** k) for i in range(1, n + 1))


def Lmod(p, D):
    if D == -3:
        chi = 1 if p % 3 == 1 else -1
        return md(Hs(p // 3, 2) * 2 * chi / 9, p), chi
    chi = 1 if p % 4 == 1 else -1
    return md(Hs(p // 4, 2) * chi / 8, p), chi


def pochs(a, n):
    mu, nu, G = [Fr(1)], [Fr(1)], [Fr(0)]
    for k in range(1, n + 1):
        mu.append(mu[-1] * (a + k - 1) / k); nu.append(nu[-1] * (1 - a + k - 1) / k)
        G.append(G[-1] + 1 / (mu[k - 1] * (k - 1 + a) ** 2))
    return mu, nu, G


def companion(abc, n):
    a, b, c = abc
    s = [Fr(0), Fr(1)]
    for k in range(2, n + 1):
        s.append((2 * (2 * k - 1) * (a * k * k - a * k + b) * s[-1] - 4 * c * (k - 1) * (2 * k - 1) * (2 * k - 3) * s[-2]) / Fr(k ** 3))
    return s


# (1)
for fam, (a, r, abc, D) in FAM.items():
    mu, nu, G = pochs(a, 40); s = companion(abc, 40)
    ok = all(s[n] == comb(2 * n, n) * Fr(r) ** (n - 1) / 2 * sum(mu[k] ** 2 * nu[n - k] * G[k] for k in range(n + 1)) for n in range(40))
    out.append(f'(1) {fam}: Pfaff form of s_n exact for n<40: {ok}')

# (2)
try:
    import sympy as sp
    x, a = sp.symbols('x a'); y = x / (x - 1)

    def th(v):
        o = [0] * (len(v) + 1)
        for j, cc in enumerate(v):
            o[j] += x * sp.diff(cc, x); o[j + 1] += cc / (1 - x)
        return o
    Z = [(1 - x) ** (-a)]; T1 = th(Z); T2 = th(T1)
    lhs = [T2[j] - x * (T2[j] + 2 * a * (T1[j] if j < len(T1) else 0) + a * a * (Z[j] if j < 1 else 0)) for j in range(3)]
    rhs = [(1 - x) ** (-a) * cc for cc in (-y * a * (1 - a), -y, 1 - y)]
    okk = all(sp.cancel(sp.powsimp(sp.expand((l - r) * (1 - x) ** a), force=True)) == 0 for l, r in zip(lhs, rhs))
    out.append('(2) Pfaff operator identity (symbolic in a): ' + str(okk))
except ImportError:
    out.append('(2) sympy not available; skipped')

# (3)
for fam, (a, r, abc, D) in FAM.items():
    good = cnt = 0
    for p in primes(5, PMAX):
        mu, nu, G = pochs(a, p)
        s = companion(abc, p)
        m = md(-a, p); mp = p - 1 - m; e = (a + m) / p; chi = (-1) ** mp
        X = lambda n: Hs(n // 2, 2) - Hs(n, 2)
        L, chiD = Lmod(p, D)
        P, S = Hs(m, 1), Hs(m, 2)
        Sig1 = sum(mu[k] ** 2 * nu[p - 1 - k] * G[k] for k in range(p))
        Sigp = sum(mu[k] ** 2 * nu[p - k] * G[k] for k in range(p + 1))
        c1 = md(Sig1, p) == md(X(m) + X(mp), p)
        c2 = md(p * p * Sigp, p ** 3) == md(chi * (1 + 2 * p * P + p * p * (2 * P * P + (1 + e - e * e) * S + e * e * X(m) + (1 - e) * X(mp))), p ** 3)
        n1 = md(s[p - 1] / p, p) == md(Fr(-chi, 2), p) * L % p
        n2 = md(p * p * s[p], p ** 3) == md(chi + Fr(abc[1], 2) * p * p * L, p ** 3)
        cnt += 1; good += c1 and c2 and n1 and n2 and chi == chiD
    out.append(f'(3) {fam}: X_m+X_m\', p^2 Sigma_p, (N1), (N2) at {good}/{cnt} primes 5<=p<{PMAX}')

# (4)
SER = [('Leg32', Fr(1, 576), 1, 8, {3: Fr(-1, 2)}, Fr(-6)),
       ('Leg54', Fr(1, 300), 1, 32, {2: Fr(6), 5: Fr(-12)}, Fr(-119)),
       ('Leg54', Fr(-1, 1350), 13, 81, {2: Fr(3), 5: Fr(3, 2)}, Fr(483, 8)),
       ('Leg54', Fr(1, 8748), 17, 160, {2: Fr(-2, 5), 3: Fr(-4, 5)}, Fr(-147, 5)),
       ('Leg54', Fr(1, 326700), 1427, 18144, {2: Fr(30, 7), 5: Fr(12, 7), 11: Fr(-24, 7)}, Fr(-165))]
for fam, z, A, B, W, cz in SER:
    (a0, r, (a, b, c), D) = FAM[fam]; lam = 4 * r
    sp_ = in_ = gs = gi = 0
    for p in primes(11, PMAX):
        if any(v % p == 0 for v in (z.denominator, (1 - lam * z).numerator, A, B, cz.numerator, cz.denominator)):
            continue
        M = p * p; s = [0, 1]
        for n in range(2, p):
            s.append((2 * (2 * n - 1) * (a * n * n - a * n + b) * s[-1] - 4 * c * (n - 1) * (2 * n - 1) * (2 * n - 3) * s[-2]) * pow(n ** 3, -1, M) % M)
        zz = md(z, M); T1 = sum((A + B * k) * s[k] * pow(zz, k, M) for k in range(p)) % M

        def lamq(l):
            q = (pow(l, p - 1, p ** 3) - 1) // p
            return (q - p * (q % p) ** 2 * pow(2, -1, p)) % M
        Xl = sum(md(ex, M) * lamq(l) for l, ex in W.items()) % M
        L, chi = Lmod(p, D)
        pred = (Xl * md(1 / (4 * c * z), M) + p * chi * md(cz / (2 * b) + Fr(A, 4), p) * L) % M
        if chi == 1:
            sp_ += 1; gs += T1 == pred
        else:
            in_ += 1; gi += T1 == pred
    out.append(f'(4) {fam} at {z}: T_1 law at {gs}/{sp_} split primes 11<=p<{PMAX} and at {gi}/{in_} inert primes')

print('\n'.join(out))
