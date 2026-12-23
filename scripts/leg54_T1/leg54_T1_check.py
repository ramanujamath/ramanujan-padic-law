"""Checks for the T_1 law of Leg54 at z = 1/8748 (sec/digits.tex, after obs:leg8748comp).

(1) The two scalar congruences (N1) s_{p-1}/p == -alpha_p/(2c) and (N2) p^2 s_p == chi + p^2 b chi alpha_p/(2c)
    (mod p, resp. p^3) for Leg54, 11 <= p < PMAX, and the same two laws for all eight C-families, 11 <= p < 100.
(2) q-series checks for Leg54 at p = 7, 11, 13: U(h x^p) == x h + 3 p^2 alpha_p x^2 h (mod p^3),
    U(h x^{p+1}) == 3 chi p x^2 h (mod p^2), and Gamma == (chi alpha_p/(2c)) h D(1) (mod p).
(3) The transport forms of (N1), (N2): sum_{k<p} K_k 27^{-k} == -27 chi L (mod p) and
    p^2 E_p == (9/2) chi + (189/4) p^2 L (mod p^3), K_k = h_k E_k, E_k = sum_{j<=k} 27^j/(j^2 h_j), h_j=(3j)!/j!^3;
    the block values A == C == -18 chi L, B == 9 chi L, and the identity T(n) = sum_i (2(-1)^(i-1)-1)/i^2, n <= 11.
(4) The T_1 law T_1 == -(6/5)(lambda_2 + 2 lambda_3) + (71/20) p chi L (mod p^2) directly from the companion,
    at every prime 11 <= p < PMAX, p != 17 (the theorem covers p == 1 mod 3).
Here chi = chi_{-3}(p), L = L(3-p, chi_{-3}) == (2/9) chi H^(2)_{floor(p/3)} (mod p) (proof of thm:legalpha).
Usage: python3 leg54_T1_check.py [PMAX]   (default 400)
"""
import sys
from fractions import Fraction as Fr
from math import comb

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
FAMS = {'L8': (12, 4, 32), '(10,3,9)': (10, 3, 9), 'Leg32': (32, 12, 256), 'Leg54': (54, 21, 729),
        '6A': (7, 2, -8), '(17,6,72)': (17, 6, 72), 'L9': (9, 3, 27), 'L5': (11, 3, -1)}


def primes(lo, hi):
    return [p for p in range(lo, hi) if p > 1 and all(p % q for q in range(2, int(p ** .5) + 1))]


def chi3(p):
    return 1 if p % 3 == 1 else -1


def Lmod(p):
    N = p // 3
    H2 = sum(pow(i, -2, p) for i in range(1, N + 1)) % p
    return 2 * chi3(p) * H2 * pow(9, -1, p) % p


def companion(fam, p, K=8):
    """v_n (n<=p) and s_n (n<p) mod p^K, s_p mod p^(K-3) as (numerator mod p^K)/p^3, alpha_p mod p^3."""
    a, b, c = FAMS[fam]
    PC = lambda n: 2 * (2 * n - 1) * (a * n * n - a * n + b)
    QC = lambda n: 4 * c * (n - 1) * (2 * n - 3) * (2 * n - 1)
    M = p ** K
    vv = [0, 1]
    for n in range(1, p + 1):
        num = PC(n) * vv[-1] - QC(n) * vv[-2]
        if n < p:
            vv.append(num * pow(n ** 3, -1, M) % M)
        else:
            assert num % p ** 3 == 0
            vv.append((num // p ** 3) % p ** (K - 3))
    v = vv[1:]
    ss = [0, 1]
    for n in range(2, p):
        ss.append((PC(n) * ss[-1] - QC(n) * ss[-2]) * pow(n ** 3, -1, M) % M)
    spnum = (PC(p) * ss[-1] - QC(p) * ss[-2]) % M  # = p^3 s_p
    assert (v[p] - v[1]) % p ** 2 == 0
    alpha = ((v[p] - v[1]) // p ** 2) % p ** 3
    return v, ss, spnum, alpha, (a, b, c)


def check_scalars(fam, p):
    v, ss, spnum, alpha, (a, b, c) = companion(fam, p)
    assert ss[p - 1] % p == 0 and spnum % p == 0
    sigma = (ss[p - 1] // p) % p
    p2sp = (spnum // p) % p ** 3
    chi = p2sp % p
    chi = -1 if chi == p - 1 else chi
    assert chi in (1, -1)
    beta = ((p2sp - chi) // p ** 2) % p if (p2sp - chi) % p ** 2 == 0 else None
    inv2c = pow(2 * c, -1, p)
    n1 = (sigma + alpha * inv2c) % p == 0
    n2 = beta is not None and (beta - b * chi * alpha * inv2c) % p == 0
    return n1, n2, chi, alpha % p, sigma, beta


def part1(out):
    out.append('(1) scalar congruences (N1), (N2)')
    bad = 0; cnt = 0
    for p in primes(11, PMAX):
        n1, n2, chi, alpha, sigma, beta = check_scalars('Leg54', p)
        L = Lmod(p)
        ok = n1 and n2 and chi == chi3(p) and alpha == 729 * chi3(p) * L % p \
            and sigma == (-chi3(p) * L * pow(2, -1, p)) % p and beta == 21 * L * pow(2, -1, p) % p
        cnt += 1; bad += (not ok)
    out.append(f'  Leg54: {cnt - bad}/{cnt} primes 11<=p<{PMAX} (also alpha_p == 729 chi L, sigma == -chi L/2, beta == 21L/2)')
    for fam in FAMS:
        c = FAMS[fam][2]
        res = [check_scalars(fam, p)[:2] for p in primes(11, 100) if c % p]
        out.append(f'  {fam}: N1 {sum(x for x, y in res)}/{len(res)}, N2 {sum(y for x, y in res)}/{len(res)}  (11<=p<100)')


# ---------- q-series (part 2)
def mul(A, B, N, M):
    C = [0] * N
    for i, x in enumerate(A[:N]):
        if x:
            for j in range(N - i):
                C[i + j] = (C[i + j] + x * B[j]) % M
    return C


def inv_series(A, N, M):
    a0 = pow(A[0], -1, M); B = [0] * N; B[0] = a0
    for n in range(1, N):
        B[n] = (-sum(A[k] * B[n - k] for k in range(1, n + 1)) * a0) % M
    return B


def part2(out, ncoef=12):
    out.append('(2) q-series checks for Leg54 (first %d coefficients)' % ncoef)
    a, b, c = FAMS['Leg54']; lam = 108
    for p in (7, 11, 13):
        K = 6; M = p ** K; N = p * ncoef + p + 5
        E = [0] * N; E[0] = 1
        for n in range(1, N):
            for i in range(N - 1, n - 1, -1):
                E[i] -= E[i - n]
        E3 = [0] * N
        for i in range(N):
            if 3 * i < N: E3[3 * i] = E[i]
        num = [1] + [0] * (N - 1); den = [1] + [0] * (N - 1)
        for _ in range(12):
            num = mul(num, E3, N, M); den = mul(den, E, N, M)
        u = mul(num, inv_series(den, N, M), N, M)
        u = [0] + [(27 * y) % M for y in u[:N - 1]]  # u = 27 eta(3t)^12/eta(t)^12 in q' (X_0(3))
        t = mul(u, inv_series([((1 if i == 0 else 0) + u[i]) % M for i in range(N)], N, M), N, M)
        om2t = [((1 if i == 0 else 0) - 2 * t[i]) % M for i in range(N)]
        nm = [(-y) % M for y in mul(t, [((1 if i == 0 else 0) - t[i]) % M for i in range(N)], N, M)]
        x = mul(nm, inv_series([(27 * y) % M for y in mul(om2t, om2t, N, M)], N, M), N, M)
        x = [(x[i] * (-1) ** i) % M for i in range(N)]  # q = -q'
        assert x[0] == 0 and x[1] == 1
        useq = lambda n: sum(comb(n, k) * (-1) ** k * comb(3 * k, k) * comb(2 * k, k) * 27 ** (n - k) for k in range(n + 1))
        F = [0] * N; xp = [1] + [0] * (N - 1)
        for n in range(N):
            if n > 0: xp = mul(xp, x, N, M)
            if not any(xp): break
            vn = comb(2 * n, n) * useq(n) % M
            F = [(F[i] + vn * xp[i]) % M for i in range(N)]
        h = mul(mul(F, F, N, M), [((1 if i == 0 else 0) - lam * x[i]) % M for i in range(N)], N, M)
        xh = mul(x, h, N, M); x2h = mul(x, xh, N, M)
        xpow = [1] + [0] * (N - 1)
        for _ in range(p): xpow = mul(xpow, x, N, M)
        hxp = mul(h, xpow, N, M); hxp1 = mul(hxp, x, N, M)
        U = lambda A: [A[p * i] for i in range(ncoef)]
        Uhxp, Uhxp1 = U(hxp), U(hxp1)
        vp = comb(2 * p, p) * useq(p); v1 = 2 * useq(1)
        alpha = ((vp - v1) // p ** 2) % p ** 3
        chi = chi3(p)
        ok1 = all((Uhxp[i] - xh[i] - 3 * p * p * alpha * x2h[i]) % p ** 3 == 0 for i in range(ncoef))
        ok2 = all((Uhxp1[i] - 3 * chi * p * x2h[i]) % p ** 2 == 0 for i in range(ncoef))
        _, ss, spnum, _, _ = companion('Leg54', p, K)
        PC = lambda n: 2 * (2 * n - 1) * (a * n * n - a * n + b)
        QC = lambda n: 4 * c * (n - 1) * (2 * n - 3) * (2 * n - 1)
        ep = (-spnum) % M; ep1 = (QC(p + 1) * ss[p - 1]) % M
        Gam = [(chi * p * 2 * xh[i] + 2 * (ep * Uhxp[i] + ep1 * Uhxp1[i])) % M for i in range(ncoef)]
        integral = all(g % p ** 3 == 0 for g in Gam)
        Gam = [(g // p ** 3) % p for g in Gam]
        gam = chi * alpha * pow(2 * c, -1, p) % p
        ok3 = all((Gam[i] - gam * (-2 * b * xh[i] + 12 * c * x2h[i])) % p == 0 for i in range(ncoef))
        out.append(f'  p={p}: U-law mod p^3 {ok1}; U(hx^(p+1)) law mod p^2 {ok2}; Gamma p-integral {integral}; Gamma law {ok3}')


def md(x, p):
    return x.numerator * pow(x.denominator, -1, p) % p


def part3(out, pmax=120):
    out.append('(3) transport forms and blocks (Leg54)')
    def T(n):
        return sum(Fr((-1) ** (k - j) * comb(n, k) * comb(n + k, k), j * j * comb(n, j) * comb(n + j, j))
                   for j in range(1, n + 1) for k in range(j, n + 1))
    tid = all(T(n) == sum(Fr(2 * (-1) ** (i - 1) - 1, i * i) for i in range(1, n + 1)) for n in range(1, 12))
    out.append(f'  identity T(n) = sum (2(-1)^(i-1)-1)/i^2 for n<=11: {tid}')
    a = Fr(1, 3); good = 0; cnt = 0
    for p in primes(11, pmax):
        chi = chi3(p); L = Lmod(p); N = p // 3; m2 = p - 1 - N
        def blk(lo, hi):
            S = Fr(0)
            for j in range(lo, hi + 1):
                r = Fr(1, j * j); acc = r
                for k in range(j + 1, hi + 1):
                    r *= (k - 1 + a) * (k - a) / (k * k); acc += r
                S += acc
            return md(S, p)
        A, B, C = blk(1, N), blk(N + 1, m2), blk(m2 + 1, p - 1)
        okb = A == (-18 * chi * L) % p and C == A and B == (9 * chi * L) % p
        okn1 = (A + B + C) % p == (-27 * chi * L) % p
        # N2': p^2 E_p mod p^3
        M = p ** 6
        Ep = Fr(0)
        for j in range(1, p + 1):
            hj = Fr(comb(3 * j, j) * comb(2 * j, j))
            Ep += Fr(27 ** j) / (j * j * hj)
        X = Ep * p * p
        assert X.denominator % p != 0
        okn2 = (X.numerator * pow(X.denominator, -1, p ** 3) - (9 * chi * pow(2, -1, p ** 3) +
                189 * p * p * L * pow(4, -1, p ** 3))) % p ** 3 == 0
        cnt += 1; good += okb and okn1 and okn2
    out.append(f'  blocks A==C==-18chiL, B==9chiL, (N1) sum, (N2) p^2E_p: {good}/{cnt} primes 11<=p<{pmax}')


def part4(out):
    out.append('(4) T_1 law at z=1/8748 directly from the companion')
    A, B = 17, 160
    good_ord = cnt_ord = good_all = cnt_all = 0
    for p in primes(11, PMAX):
        if p == 17: continue
        M = p ** 4
        _, ss, _, _, _ = companion('Leg54', p, 6)
        z = pow(8748, -1, M)
        T1 = sum((A + B * k) * ss[k] * pow(z, k, M) for k in range(p)) % p ** 2
        def lam(l):
            qt = ((pow(l, p - 1, p ** 3) - 1) // p) % p ** 2
            return (qt - p * qt * qt * pow(2, -1, p ** 2)) % p ** 2
        L = Lmod(p)
        pred = (-6 * pow(5, -1, p ** 2) * (lam(2) + 2 * lam(3)) + 71 * pow(20, -1, p ** 2) * p * chi3(p) * L) % p ** 2
        ok = T1 == pred
        cnt_all += 1; good_all += ok
        if p % 3 == 1:
            cnt_ord += 1; good_ord += ok
    out.append(f'  all primes: {good_all}/{cnt_all}; p == 1 mod 3: {good_ord}/{cnt_ord}  (11<=p<{PMAX}, p != 17)')


if __name__ == '__main__':
    out = []
    part1(out); part2(out); part3(out); part4(out)
    print('\n'.join(out))
