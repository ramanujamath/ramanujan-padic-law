"""Checks for Section 13 of notes/level1_construction.tex (level-one family (1/2)(1/6)(5/6)).

  1. genus rule chi = chi_K * chi_real for all 11 rows;
  2. the closed form c' = -(25/3) z A R(h1)(tau0) / (sqrt(1-z) L(2,chi)) against the tabulated c,
     with a majorant bound for the tail of the q-series of h1 = E6/sqrt(E4);
  4. (last block) the chi-irregular primes 7 <= p < 3000 (p | L(3-p,chi)) and v_p of the p-adic L-value
     L_p(2, chi*omega^{-1}) == -(1/f) sum_{r<p^2, p!|r} r^{-2} g2(r mod f)  (mod p^2), g2 built with (p^2)^{-1} mod f;
     this is -B_{k,chi}/k with k = p^2-p-1, by the Kummer congruence.
  3. the mod p^4 law with the tabulated c at the three primes p > 200 dividing B
     (263, 10177, 1045493) and at all good primes 211 <= p < PMAX (default 3000).

L(3-p, chi) mod p uses  B_{k,chi} == (pf)^{-1} sum_{a<=pf} chi(a) a^k  (mod p), k = p-2, reduced to
  B_{p-2,chi} == ((p-2)/f) sum_{r=1}^{p-1} r^{-2} g(r mod f),  g(c) = sum_u chi(u) ((u-c) pbar mod f),
and is validated against the exact generalized Bernoulli number at small primes.
Usage: python3 check_level1_final.py [PMAX]
"""
import csv, os, sys, math, json
from fractions import Fraction as Fr
import numpy as np, sympy as sp, mpmath as mp

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
here = os.path.dirname(os.path.abspath(__file__))
rows = {int(r['d']): r for r in csv.DictReader(open(os.path.join(here, '..', 'data', 'law_table_level1.csv')))}


def AB(r):
    return tuple(map(int, r['polynomial'].replace('n', '').split('+')))


# ---------- L(3-p, chi) mod p
_ct = {}


def L_mod_p(D, p):
    f = abs(D)
    if D not in _ct:
        _ct[D] = np.array([int(sp.kronecker_symbol(D, u)) if math.gcd(u, f) == 1 else 0 for u in range(f)], dtype=float)
    c = _ct[D]
    h = ((np.arange(f, dtype=np.int64) * pow(p, -1, f)) % f).astype(float)
    g = np.rint(np.fft.irfft(np.fft.rfft(c) * np.conj(np.fft.rfft(h)), n=f)).astype(np.int64)
    inv = [0, 1] + [0] * (p - 2)
    for i in range(2, p):
        inv[i] = (p - (p // i) * inv[p % i] % p) % p
    inv = np.array(inv[1:], dtype=np.int64)
    r = np.arange(1, p, dtype=np.int64)
    s = int(np.sum((inv * inv % p) * (g[r % f] % p) % p) % p)
    k = p - 2
    return (-(k * s * pow(f, -1, p)) * pow(k, -1, p)) % p


_B = {}


def bern(k):
    if k not in _B:
        b = sp.bernoulli(k)
        _B[k] = Fr(-1, 2) if k == 1 else Fr(int(b.p), int(b.q))
    return _B[k]


def L_exact(D, p):
    k, f = p - 2, abs(D)
    tot = sum(sp.kronecker_symbol(D, a) * sum(math.comb(k, i) * bern(i) * Fr(a, f) ** (k - i) for i in range(k + 1))
              for a in range(1, f + 1))
    return -f ** (k - 1) * tot / k


# ---------- S(p) mod p^4 with p-adic valuation tracking
def strip(x, p):
    v = 0
    while x % p == 0:
        x //= p; v += 1
    return x, v


def S_mod(A, B, j, p):
    M = p ** 4; jinv = pow(j % M, -1, M); u, v, s = 1, 0, 0
    for n in range(p):
        if v < 4:
            s = (s + p ** v * u * (A * n + B)) % M
        num = den = 1
        for i in range(1, 7):
            x, e = strip(6 * n + i, p); num = num * x % M; v += e
        for i in range(1, 4):
            x, e = strip(3 * n + i, p); den = den * x % M; v -= e
        x, e = strip(n + 1, p); den = den * pow(x, 3, M) % M; v -= 3 * e
        u = u * num % M * pow(den, -1, M) % M * jinv % M
    return s


def law(d, p):
    r = rows[d]; j = int(r['j']); D = int(r['chi=psi (disc)']); c = Fr(r['c']); A, B = AB(r)
    M = p ** 4
    cm = c.numerator * pow(c.denominator, -1, p) % p
    rhs = (B * int(sp.kronecker_symbol(D, p)) * p + p ** 3 * (cm * L_mod_p(D, p) % p)) % M
    return (S_mod(A, B, j, p) - rhs) % M == 0


def _vpow(base, e, m):
    res = np.ones_like(base); b = base % m
    while e:
        if e & 1: res = (res * b) % m
        b = (b * b) % m; e >>= 1
    return res


def Lp2_mod_p2(D, p):
    f, M = abs(D), p * p
    c = np.array([int(sp.kronecker_symbol(D, u)) if math.gcd(u, f) == 1 else 0 for u in range(f)], dtype=float)
    h = ((np.arange(f, dtype=np.int64) * pow(M, -1, f)) % f).astype(float)
    g = np.rint(np.fft.irfft(np.fft.rfft(c) * np.conj(np.fft.rfft(h)), n=f)).astype(np.int64)
    r = np.arange(1, M, dtype=np.int64); r = r[r % p != 0]
    ri = _vpow(r, p * p - p - 1, M)
    s = int(np.sum((ri * ri % M) * (g[r % f] % M) % M) % M)
    return (-s * pow(f, -1, M)) % M


def fund_disc(n):
    s = 1 if n > 0 else -1; core = 1
    for q, e in sp.factorint(abs(n)).items():
        if e % 2: core *= q
    D = s * core
    return D if D % 4 == 1 else 4 * D


if __name__ == '__main__':
    for D, p in [(-15, 13), (-15, 17), (-15, 29), (-20, 23), (-132, 41), (-1320, 31), (-1320, 53)]:
        e = L_exact(D, p)
        assert (e.numerator * pow(e.denominator, -1, p)) % p == L_mod_p(D, p)
    print('L(3-p,chi) mod p formula validated at 7 primes')

    print('genus rule:')
    for d, r in rows.items():
        w = 1 - Fr(r['z']); Dr = fund_disc(w.numerator * w.denominator); dK = fund_disc(-d)
        prod = dK if Dr == 1 else fund_disc(dK * Dr)
        print(f'  d={d:4d}  d_K={dK}  D_real={Dr}  ->  {prod}   table {r["chi=psi (disc)"]}', 'OK' if prod == int(r['chi=psi (disc)']) else 'MISMATCH')

    mp.mp.dps = 70; N = 90
    sig = lambda n, k: sum(t ** k for t in sp.divisors(n))
    E4 = [Fr(1)] + [Fr(240 * sig(n, 3)) for n in range(1, N)]
    E6 = [Fr(1)] + [Fr(-504 * sig(n, 5)) for n in range(1, N)]
    g = [Fr(1)] + [Fr(0)] * (N - 1)                      # g = E4^(-1/2)
    for n in range(1, N):
        g2 = [sum(g[i] * g[m - i] for i in range(m + 1)) for m in range(n)]
        rest = sum(g[i] * g[n - i] for i in range(1, n))
        g[n] = -(sum(g2[m] * E4[n - m] for m in range(1, n)) + rest + g2[0] * E4[n]) / 2
    h = [sum(E6[i] * g[n - i] for i in range(n + 1)) for n in range(N)]
    assert all(x.denominator == 1 for x in h)
    M = lambda x: (1 + 504 * mp.nsum(lambda k: sig(int(k), 5) * x ** k, [1, 200])) / mp.sqrt(1 - 240 * mp.nsum(lambda k: sig(int(k), 3) * x ** k, [1, 200]))
    x1 = mp.mpf('0.0035'); Mx1 = M(x1)
    print('c\' vs c (majorant M(0.0035) = %s):' % mp.nstr(Mx1, 5))
    for d, r in rows.items():
        tau = mp.mpc(0, mp.sqrt(d) / 2) if d % 4 == 0 else mp.mpc(0.5, mp.sqrt(d) / 2)
        x, y = mp.re(tau), mp.im(tau)
        R = mp.pi ** 2 / 90 * y ** 2 - 62 * mp.zeta(3) / (240 * mp.pi * y) + sum(
            mp.mpf(int(h[n])) / n ** 2 * (1 + 1 / (2 * mp.pi * n * y)) * mp.e ** (-2 * mp.pi * n * y) * mp.cos(2 * mp.pi * n * x) for n in range(1, N)) / 120
        x0 = mp.e ** (-2 * mp.pi * y)
        tail = Mx1 * (x0 / x1) ** N / (1 - x0 / x1) / 120 * (1 + 1 / (2 * mp.pi * y))
        z = Fr(r['z']); zz = mp.mpf(z.numerator) / z.denominator; A, B = AB(r); D = int(r['chi=psi (disc)']); f = abs(D)
        L2 = sum(int(sp.kronecker_symbol(D, a)) * mp.zeta(2, mp.mpf(a) / f) for a in range(1, f + 1) if math.gcd(a, f) == 1) / f ** 2
        cp = -mp.mpf(25) / 3 * zz * A * R / (mp.sqrt(1 - zz) * L2); c = Fr(r['c'])
        print(f'  d={d:4d}  R(h1)(tau0)={mp.nstr(R, 15)}  tail<={mp.nstr(tail, 3)}  c={c}  |c\'-c|={mp.nstr(abs(cp - mp.mpf(c.numerator) / c.denominator), 3)}')

    for d, p in [(43, 263), (67, 10177), (163, 1045493)]:
        print(f'p | B: d={d} p={p}  L(3-p,chi) mod p = {L_mod_p(int(rows[d]["chi=psi (disc)"]), p)}  law mod p^4:', law(d, p))

    summary = {}
    for d, r in rows.items():
        j = int(r['j']); D = int(r['chi=psi (disc)']); c = Fr(r['c']); A, B = AB(r)
        bad = set(sp.primefactors(d * abs(j) * abs(j - 1728) * A * abs(D) * c.denominator)) | {2, 3}
        ok = fail = reg = 0; logP = 0.0; failed = []
        for p in sp.primerange(211, PMAX):
            if p in bad:
                continue
            if law(d, p):
                ok += 1
                if L_mod_p(D, p) != 0:
                    reg += 1; logP += math.log(p)
            else:
                fail += 1; failed.append(p)
        summary[d] = dict(holds=ok, fails=fail, failed=failed, regular_primes=reg, log_product_regular=round(logP, 1))
        print(d, summary[d])
    json.dump(summary, open(os.path.join(here, '..', 'data', f'level1_law_check_211_{PMAX}.json'), 'w'), indent=1)

    irr = {}
    for d, r in rows.items():
        D = int(r['chi=psi (disc)']); c = Fr(r['c']); j = int(r['j']); A, B = AB(r)
        bad = set(sp.primefactors(6 * d * abs(j) * abs(j - 1728) * A * abs(D)))
        lst = []
        for p in sp.primerange(7, 3000):
            if p not in bad and L_mod_p(D, p) == 0:
                lst.append(dict(p=int(p), vp_Lp2='1' if Lp2_mod_p2(D, p) % (p * p) else '>=2',
                                vp_c=-int(sp.multiplicity(p, c.denominator))))
        irr[d] = dict(bad_primes=[int(q) for q in sorted(bad)], irregular=lst)
        print('irregular', d, irr[d])
    json.dump(irr, open(os.path.join(here, '..', 'data', 'level1_irregular_primes.json'), 'w'), indent=1)
