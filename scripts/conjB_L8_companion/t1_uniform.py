"""The L8 companion law T_1 mod p^2 for the five L8 series with rational W_z (obs:L8T1uniform in sec/digits.tex).

T_1 = sum_{k<p} (A+Bk) s_k z^k, s the companion of L8 (s_0=0, s_1=1, recurrence n^3 y_n = P(n)y_{n-1} - Q(n)y_{n-2},
P(n)=2(2n-1)(12n^2-12n+4), Q(n)=128(n-1)(2n-3)(2n-1)).  Checked law, with lambda_l = (1/p)log_p(l^{p-1}) mod p^2,
X^lam = sum_l a_l lambda_l (W_z = prod l^{a_l}, a_l from the p^2 column of tab:main), E = E_{p-3}:
      T_1 == X^lam/(4cz) + kappa_z * chi_{-4}(p) * p * E_{p-3}   (mod p^2),   c = 32,
   (a) at all primes 11 <= p < PMAX prime to den(z)  (exact rational recurrence mod p^2);
   (b) at the ordinary primes 11 <= p <= PK: kappa*(theta h)(tau_z) == X^lam (mod p^2), i.e. (1 - 1/p) log_p W_z, where
       theta h = sum (g_n - chi_{-4}(p) p g_{n/p}) n^{-2} q^n, g = 2 F theta_q x, kappa = 2cBz/sqrt(P(z)), computed from
       the Katz expansion (theta h/s) H^M == Q (mod p^2), M = p(p+3)/2 (tail of 60 coefficients checked to vanish),
       as in scripts/g1z_padic_check.py; the q-expansions come from the mirror map q = x exp(int (1/(F sqrt P) - 1) dx/x).
       So 4cz T_1 == kappa (theta h)(tau_z) + 4cz kappa_z chi p E_{p-3} (mod p^2): theorem thm:wronskian(c) to second order.
   (c) the archimedean ratios r_z of obs:L8archV are r_z = 1/(64 z) for all ten L8 series (arithmetic on that table).
Requires python-flint, sympy.     (b2) for comparison, the depleted f = theta h - p V(theta U h) of thm:wronskian (M = p(p+3)/2): kappa f(tau_z) == 4cz T_1
       mod p but not mod p^2 at the ordinary pairs p <= PD.
Usage: python3 t1_uniform.py [PMAX [PK [PD]]]   (defaults 400, 31, 23; (b2) takes a few minutes)
Output: data/anomalous/outside/conjB_L8_T1_uniform.txt
"""
import sys, os
from fractions import Fraction as Fr
import flint
from sympy import primerange, euler
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
from g1z_padic_check import Ring, revert, modp, logp, vp
a_, b_, c_ = 12, 4, 32
# z: (A, B, {l: a_l}) with X = sum a_l q(l) the p^2 column of tab:main, W_z = prod l^{a_l}; kappa_z
SER = {'1/64': (1, 6, {2: Fr(-1)}, Fr(-1, 4)),
       '1/1600': (61, 462, {2: Fr(3), 5: Fr(-2)}, Fr(19, 4)),
       '-1/128': (7, 30, {2: Fr(2)}, Fr(7, 4)),
       '-1/768': (11, 70, {2: Fr(-1), 3: Fr(1)}, Fr(25, 12)),
       '-1/156800': (2081, 24882, {2: Fr(10, 3), 5: Fr(-2), 7: Fr(2, 3)}, Fr(3171, 12))}
TEN = {Fr(1, 64): Fr(1), Fr(1, 160): Fr(5, 2), Fr(1, 800): Fr(25, 2), Fr(1, 1600): Fr(25), Fr(1, 156832): Fr(4901, 2),
       Fr(-1, 128): Fr(-2), Fr(-1, 768): Fr(-12), Fr(-1, 1568): Fr(-49, 2), Fr(-1, 156800): Fr(-2450), Fr(-1, 32): Fr(-1, 2)}
def rec(n): return 2 * (2 * n - 1) * (a_ * n * n - a_ * n + b_), 4 * c_ * (n - 1) * (2 * n - 3) * (2 * n - 1)
def T1(p, M, A, B, zf):
    zz = modp(zf, M); s = [0, 1]
    for n in range(2, p):
        P, Q = rec(n); s.append((P * s[-1] - Q * s[-2]) * pow(n ** 3, -1, M) % M)
    return sum((A + B * k) * s[k] * pow(zz, k, M) for k in range(p)) % M
def lam(l, p, M):
    q = (pow(l, p - 1, p ** 3) - 1) // p % M
    return (q - p * q * q * pow(2, -1, M)) % M
def law(p, z):
    A, B, W, kap = SER[z]; zf = Fr(z); M = p * p
    chi = 1 if p % 4 == 1 else -1; E = int(euler(p - 3)) % M
    Xl = sum(modp(e, M) * lam(l, p, M) for l, e in W.items()) % M
    return (modp(1 / (4 * c_ * zf), M) * Xl + modp(kap, M) * chi * p * E) % M, T1(p, M, A, B, zf), Xl
def vint(N):
    v = [1, 8]
    for n in range(2, N):
        P, Q = rec(n); v.append((P * v[-1] - Q * v[-2]) // n ** 3)
    return v[:N]
def qx_exact(N):
    flint.ctx.cap = N + 5
    v = vint(N + 2)
    F = flint.fmpq_series(v, prec=N + 1); P = flint.fmpq_series([1, -4 * a_, 16 * c_], prec=N + 1)
    u = [flint.fmpq(c) for c in (P.rsqrt() * F.inv()).coeffs()] + [flint.fmpq(0)] * (N + 2)
    e = flint.fmpq_series([u[k + 1] for k in range(N)], prec=N).integral().exp()
    ec = e.coeffs(); q = [0] + [ec[k] if k < len(ec) else 0 for k in range(N - 1)]
    out = []
    for c in q:
        c = flint.fmpq(c); assert c.q == 1; out.append(int(c.p))
    return out, v
def katz_thetah(p, K=2, depleted=False):
    M = (p + 3) // 2 * p ** (K - 2) if K > 1 else 1
    if depleted: M = (p + 3) // 2 * p   # f = theta h - p V(theta U h) needs the Frobenius lift, hence a larger M
    N = M * (p - 1) // 2 + p + 80
    smax = 0
    while p ** (smax + 1) < N: smax += 1
    m = K + 2 * smax; pm = p ** m; pK = p ** K
    qx, v = qx_exact(N + 10)
    R = Ring(pm, N); qX = R.P([c % pm for c in qx[:N]]); xq = revert(R, qX)
    Fq = R.comp(R.P([c % pm for c in v[:N]]), xq)
    g = 2 * R.mul(Fq, R.theta(xq)); gc = [int(c) for c in g.coeffs()] + [0] * N
    chi = 1 if p % 4 == 1 else -1; coef = [0] * N
    for n in range(1, N):
        s, mm = 0, n
        while mm % p == 0: mm //= p; s += 1
        num = (gc[n] - (chi * p * gc[n // p] if s else 0)) % pm
        if depleted and s: num = 0
        if s and num:
            assert num == 0 or vp(num, p) >= 2 * s; num //= p ** (2 * s)
        coef[n] = num * pow(mm * mm, -1, pK) % pK
    RK = Ring(pK, N); qXK = RK.P([c % pK for c in qx[:N]])
    hs = RK.mul(RK.comp(RK.P(coef), qXK), RK.P([1, -4 * a_, 16 * c_]).inverse_sqrt_trunc(N))
    H = RK.P([c % p for c in v[:p]])
    cs = [int(c) % pK for c in RK.mul(hs, H.pow_trunc(M, N)).coeffs()] + [0] * N
    assert not any(cs[N - 60:N]), 'Katz expansion not polynomial'
    return cs, [int(c) for c in H.coeffs()], M
if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400; PK = int(sys.argv[2]) if len(sys.argv) > 2 else 31
    PD = int(sys.argv[3]) if len(sys.argv) > 3 else 23
    out = []
    for z in SER:
        ok = n = 0
        for p in primerange(11, PMAX):
            if Fr(z).denominator % p == 0: continue
            pred, t, _ = law(p, z); n += 1; ok += (pred == t)
        out.append('(a) %s: T_1 law mod p^2 at %d/%d primes 11<=p<%d' % (z, ok, n, PMAX))
    for p in primerange(11, PK + 1):
        cs, H, M = katz_thetah(p); pK = p * p; row = []
        for z in SER:
            A, B, W, kap = SER[z]; zf = Fr(z)
            if zf.denominator % p == 0: continue
            zm = modp(zf, pK); Hz = sum(c * pow(zm, i, pK) for i, c in enumerate(H)) % pK
            if Hz % p == 0: row.append('%s: supersingular' % z); continue
            Qz = sum(c * pow(zm, i, pK) for i, c in enumerate(cs)) % pK
            Ch = modp(2 * c_ * B * zf, pK) * Qz * pow(Hz, -M, pK) % pK
            pred, t, Xl = law(p, z)
            lw = modp(sum(e * logp(l, p, 4) for l, e in W.items()) * (p - 1) / p, pK)
            d = (modp(4 * c_ * zf, pK) * t - Ch) % pK
            chi = 1 if p % 4 == 1 else -1; E = int(euler(p - 3)) % p
            row.append('%s: kappa theta h = (1-1/p)log W: %s, = X^lam: %s, (4czT1 - kappa theta h)/p = 4cz kappa_z chi E: %s'
                       % (z, Ch == lw, Ch == Xl, d % p == 0 and (d // p - modp(4 * c_ * zf * kap, p) * chi * E) % p == 0))
        out.append('(b) p=%d (M=%d): ' % (p, M) + '; '.join(row))
    for p in primerange(11, PD + 1):
        cs, H, M = katz_thetah(p, depleted=True); pK = p * p; row = []
        for z in SER:
            A, B, W, kap = SER[z]; zf = Fr(z)
            if zf.denominator % p == 0: continue
            zm = modp(zf, pK); Hz = sum(c * pow(zm, i, pK) for i, c in enumerate(H)) % pK
            if Hz % p == 0: continue
            Qz = sum(c * pow(zm, i, pK) for i, c in enumerate(cs)) % pK
            Cf = modp(2 * c_ * B * zf, pK) * Qz * pow(Hz, -M, pK) % pK
            d = (Cf - modp(4 * c_ * zf, pK) * law(p, z)[1]) % pK
            row.append('%s: (kappa f - 4cz T1) = 0 mod p: %s, /p mod p = %s' % (z, d % p == 0, d // p))
        out.append('(b2) depleted f, p=%d (M=%d): ' % (p, M) + '; '.join(row))
    out.append('(c) r_z * 64 z = 1 for all ten L8 series: %s' % all(r * 64 * z == 1 for z, r in TEN.items()))
    txt = '\n'.join(out); print(txt)
    fn = os.path.join(HERE, '..', '..', 'data', 'anomalous', 'outside', 'conjB_L8_T1_uniform.txt')
    open(fn, 'w').write(txt + '\n')
