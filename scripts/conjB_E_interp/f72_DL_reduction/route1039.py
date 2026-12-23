"""Round 6 for (17,6,72) (E): the (10,3,9) route (thm:f1039route, prop:sigmap1, obs:apfr in sec/digits.tex).
(1) Exact twisted transform: (10,3,9) rho_n(v) = sum_k C°(n+v,k+v) G'_k(v), with G' the unsigned Franel recurrence
    (k+v)^2 G_k - (7(k+v)(k+v-1)+2) G_{k-1} - 8(k+v-1)^2 G_{k-2} = v^2 binom(-v,k), mod v^4, n<=12.
(2) Exact block identity at n=mp (p=11,13) and formula (*) with lambda=1, c'_r=(-1)^{r-1}/r, modulo p^4 and v^3.
(3) The symbolic derivation (Steps 1-4 with lambda=1, unsigned good side, v^3 dropped) and the six congruences (E1)-(E6).
(4) (E1)-(E6) numerically at 11<=p<hi.
(5) Closed form of sigma (n<=30, exact), sigma_{p-1} == (7/48) p B_{p-3} mod p^2, the Apery-Franel sum
    sum_{m<p}(2m+1)B_m with B_n=sum_k C(n,k)C(n+k,k)sigma_k (Apery recurrence with forcing 2(2n+1)), and its numerical law
    sum_{m<p}(2m+1)B_m == 4 p sigma_{p-1} mod p^3, which with (5) is equivalent to obs:f72Cclosed(a).
Usage: python3 route1039.py hi"""
import os, sys
from fractions import Fraction as Fr
from math import comb, factorial
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from base import *
from f72_DL_fast import primes, bmod
import sympy as sp
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
# ---------- (1) exact transform
def Gun(Nn, s):
    return Gseq(Nn, s, lam=1, ap=-7, bp=-2, cp=-8)
G = Gun(13, 1); r = rseq(10, 3, 9, 13, 1)
ok1 = all(mul(r[n], inv(beta(n, 1))) == [sum(x) for x in zip(*[mul(binomv(n, k, 1), G[k]) for k in range(n + 1)])] for n in range(13))
print('(1) exact twisted transform for (10,3,9), lambda=1, n<=12, mod v^4:', ok1)
# ---------- (2) block identity and (*)
def vp(x, p):
    if x == 0: return 99
    n_, d = x.numerator, x.denominator; e = 0
    while n_ % p == 0: n_ //= p; e += 1
    while d % p == 0: d //= p; e -= 1
    return e
def er(aa, j0, p, r_):
    P = ONE
    for s_ in range(1, r_): P = mul(P, lin(1 - Fr(aa * p, s_), 0))
    Dd = ONE
    for t_ in range(1, r_ + 1): Dd = mul(Dd, lin(1 + Fr(p * j0, t_), Fr(p, t_)))
    return mul(P, inv(Dd))
def onesums(p):
    """phi_i[r] (unsigned 6A with parameter w), S_r(w)/w^2 at 0, and the one-block sums with c'_r=(-1)^{r-1}/r"""
    y = [ONE]; ym1 = [Fr(0)] * K; S = [[Fr(0)] * K]; Sm1 = ONE
    for r_ in range(1, p):
        x = lin(r_, 1); x1 = lin(r_ - 1, 1)
        t = sc(7, mul(x, x1)); t[0] += 2
        def step(arr, prev2):
            return mul(add(mul(t, arr[r_ - 1]), sc(8, mul(mul(x1, x1), prev2))), inv(mul(x, x)))
        y.append(step(y, y[r_ - 2] if r_ >= 2 else ym1)); S.append(step(S, S[r_ - 2] if r_ >= 2 else Sm1))
    H = [Fr(0)]; H2 = [Fr(0)]
    for i in range(1, p): H.append(H[-1] + Fr(1, i)); H2.append(H2[-1] + Fr(1, i * i))
    d = dict(A0=Fr(0), A1=Fr(0), A2=Fr(0), BKK=Fr(0), BaK=Fr(0), Baa=Fr(0), sig=Fr(0))
    for r_ in range(1, p):
        cr = Fr((-1) ** (r_ - 1), r_); f0, f1, f2 = y[r_][0], y[r_][1], y[r_][2]
        Hr, Hp, H2r, H2p = H[r_], H[r_ - 1], H2[r_], H2[r_ - 1]
        d['A0'] += cr * f0; d['A1'] += cr * (f1 - f0 * Hr); d['A2'] += -cr * f0 * Hp
        d['BKK'] += cr * (f2 - f1 * Hr + f0 * (Hr * Hr + H2r) / 2); d['BaK'] += cr * (-f1 * Hp + f0 * Hp * Hr)
        d['Baa'] += cr * f0 * (Hp * Hp - H2p) / 2; d['sig'] += cr * S[r_][2]
    return d
for p, M in ((11, 3), (13, 2)):
    s = onesums(p); Gp = Gun(M * p + 1, p); rr = rseq(10, 3, 9, M * p + 1, p)
    for m in range(1, M + 1):
        lhs = mul(rr[m * p], inv(beta(m * p, p))); exact = [Fr(0)] * K; approx = [Fr(0)] * K
        for j in range(m + 1):
            aa = m - j; ker = binomv(m * p, j * p, p); bA = Gp[j * p]
            if aa > 0:
                for r_ in range(1, p):
                    bA = add(bA, mul(sc(aa * p * Fr((-1) ** (r_ - 1), r_), er(aa, j, p, r_)), Gp[j * p + r_]))
            exact = add(exact, mul(ker, bA))
            Kv = lin(j, 1); a = Fr(aa)
            inner = add(add(lin(s['A0'], 0), sc(p, add(sc(s['A1'], Kv), lin(s['A2'] * a, 0)))),
                        sc(p * p, add(add(sc(s['BKK'], mul(Kv, Kv)), sc(s['BaK'] * a, Kv)), lin(s['Baa'] * a * a, 0))))
            blk = mul(Gp[j * p], add(ONE, sc(a * p, inner)))
            if aa > 0 and j >= 1: blk = add(blk, mul(Gp[j * p - 1], sc(aa * p ** 3 * s['sig'], mul(Kv, Kv))))
            approx = add(approx, mul(ker, blk))
        err = add(approx, sc(-1, lhs))
        print('(2) p=%d m=%d exact block identity: %s; (*): v_p(error) in v^0..v^2 = %d' % (p, m, exact == lhs, min(vp(x, p) for x in err[:3])))
# ---------- (3) symbolic
p_, A0, A1, A2, BKK, BaK, Baa, Bn, sg, N, a, K0, K2 = sp.symbols('p A0 A1 A2 BKK BaK Baa B sigma N a K0 K2')
def trunc(e):
    e = sp.expand(e); return sum(e.coeff(p_, i) * p_ ** i for i in range(4))
def ffd(expr, var):
    rem = sp.expand(expr); out = {}
    for dd in range(sp.Poly(rem, var).degree(), -1, -1):
        P = sp.Poly(rem, var); c = P.coeff_monomial(var ** dd) if P.degree() >= dd else 0
        if c != 0: out[dd] = sp.expand(c); rem = sp.expand(rem - c * sp.expand_func(sp.ff(var, dd)))
    return out
Kk = N - a
W = trunc(1 + a * p_ * (A0 + p_ * (A1 * Kk + A2 * a) + p_ ** 2 * (BKK * Kk ** 2 + BaK * a * Kk + Baa * a ** 2)))
coefG = sp.expand(W - p_ ** 3 * (Bn / 9) * (N ** 3 + 2 * Kk ** 3 - a ** 3))
res = {}
for i, cf in ffd(coefG, a).items(): res[i] = res.get(i, 0) + cf * sp.expand_func(sp.ff(N, i))
for i, cf in ffd(sp.expand((N - a) * (sp.Rational(7, 6) * Bn * Kk + a * sg)), a).items():
    res[i + 1] = res.get(i + 1, 0) + p_ ** 3 * N * cf * sp.expand_func(sp.ff(N - 1, i))
res = {i: sp.expand(trunc(c)) for i, c in res.items()}
print('(3) c0 =', res[0])
L3, rm3 = sp.div(sp.Poly(res[3], N), sp.Poly(N * (N - 1) * (N - 2), N)); print('    c3 = N(N-1)(N-2) *', sp.factor(L3.as_expr()))
L2, rm2 = sp.div(sp.Poly(res[2], N), sp.Poly(N * (N - 1), N)); print('    c2 = N(N-1) * (', sp.collect(L2.as_expr(), [N, p_]), ')')
gam = p_ ** 2 * N ** 2 * (K0 - 2 * N * K2) - sp.Rational(2, 9) * p_ ** 3 * Bn * N ** 2 * (4 - N)
d1 = sp.expand(res[1] - gam - sp.Rational(1, 9) * p_ ** 3 * Bn * N * (10 * N ** 2 - 10 * N + 3))
print('    L2 + p^3 B (N-1) =', sp.collect(sp.expand(L2.as_expr() + p_ ** 3 * Bn * (N - 1)), [N, p_]))
for k in range(4): print('    [N^%d](c1 - gamma - p^3 B N(10N^2-10N+3)/9) =' % k, sp.collect(d1.coeff(N, k), p_))
# ---------- (4) numerics, mod p^4
def fast(p):
    P = p ** 4; I = lambda z: pow(z % P, -1, P)
    def ml(A, Bb): return [(A[0] * Bb[0]) % P, (A[0] * Bb[1] + A[1] * Bb[0]) % P, (A[0] * Bb[2] + A[1] * Bb[1] + A[2] * Bb[0]) % P]
    def si(A):
        i0 = I(A[0]); r1 = (-A[1] * i0) % P * i0 % P; r2 = (-(A[1] * r1 + A[2] * i0)) % P * i0 % P; return [i0, r1, r2]
    y = [[1, 0, 0]]; ym1 = [0, 0, 0]; S = [[0, 0, 0]]; Sm1 = [1, 0, 0]
    A0_ = A1_ = A2_ = bkk = bak = baa = sgm = 0; H = H2 = 0; i2 = I(2)
    for r_ in range(1, p):
        x = [r_, 1, 0]; x1 = [r_ - 1, 1, 0]; t = ml([7 * r_ % P, 7, 0], x1); t = [(t[0] + 2) % P, t[1], t[2]]
        ix2 = si(ml(x, x)); x1s = ml(x1, x1)
        def st(pr, pr2):
            u = ml(t, pr); w = ml(x1s, pr2); return ml([(u[i] + 8 * w[i]) % P for i in range(3)], ix2)
        yn = st(y[-1], y[-2] if r_ >= 2 else ym1); Sn = st(S[-1], S[-2] if r_ >= 2 else Sm1); y.append(yn); S.append(Sn)
        Hp, H2p = H, H2; H = (H + I(r_)) % P; H2 = (H2 + I(r_ * r_)) % P
        cr = (-1) ** (r_ - 1) * I(r_) % P; f0, f1, f2 = yn
        A0_ += cr * f0; A1_ += cr * (f1 - f0 * H); A2_ += -cr * f0 * Hp
        bkk += cr * (f2 - f1 * H + f0 * (H * H + H2) * i2); bak += cr * (-f1 * Hp + f0 * Hp * H); baa += cr * f0 * (Hp * Hp - H2p) * i2
        sgm += cr * Sn[2]
    k0 = k2 = 0; h = 0
    for r_ in range(1, p):
        c = comb(2 * r_, r_) % (p * P); k0 = (k0 + c * I(r_ * r_)) % P
        k2 = (k2 + (c * pow(r_ * r_, -1, p * P) % (p * P)) * pow(1, 1) * 0) if False else k2
        k2 = (k2 + c * pow(r_ * r_, -1, p * P) * h) % (p * P); h = (h + pow(r_, -1, p * P)) % (p * P)
    k2 = k2 * p % P
    return [z % P for z in (A0_, A1_, A2_, bkk, bak, baa, sgm)] + [k0, k2, bmod(p)]
bad = [0] * 6; n = 0
for p in primes(11, hi):
    n += 1; P = p ** 4; I = lambda z: pow(z % P, -1, P)
    A0_, A1_, A2_, bkk, bak, baa, sgm, k0, k2, B = fast(p)
    E = [(3 * B + 2 * bkk - 2 * bak + 2 * baa - 2 * sgm) % p, (-2 * B - 2 * bkk + bak + sgm) % p,
         (p * p * (A2_ - A1_) + p ** 3 * (7 * B * I(6) + 3 * bkk - 3 * bak + 3 * baa - sgm)) % P,
         (p * A0_ + p * p * (A2_ - A1_) + p ** 3 * (bkk - bak + baa)) % P,
         (p * p * (A1_ - k0) + p ** 3 * (4 * B * I(3) - 2 * bkk + bak)) % P, (2 * p * p * k2 + p ** 3 * (B * I(2) + bkk)) % P]
    for i in range(6): bad[i] += E[i] != 0
print('(4) (E1)-(E6) at primes 11<=p<%d: %d primes, failures' % (hi, n), bad)
# ---------- (5) sigma
def Hs(n, e): return sum(Fr(1, i ** e) for i in range(1, n + 1))
s = [Fr(0), Fr(1)]
for m in range(1, 30): s.append(((7 * m * m + 7 * m + 2) * s[m] + 8 * m * m * s[m - 1]) / ((m + 1) ** 2))
cf = all(s[m] == Fr(1, 8) * sum(comb(m, k) ** 3 * (Hs(k, 2) + Hs(m - k, 2) + 3 * (Hs(k, 1) - Hs(m - k, 1)) ** 2) for k in range(m + 1)) for m in range(31))
print('(5) closed form 8 sigma_n = sum_k C(n,k)^3 (H2_k+H2_{n-k}+3(H_k-H_{n-k})^2), n<=30:', cf)
b1 = b2 = 0; n = 0
for p in primes(11, hi):
    n += 1; Q = p ** 5; I = lambda z: pow(z % Q, -1, Q)
    sg_ = [0, 1]
    for m in range(1, p - 1): sg_.append(((7 * m * m + 7 * m + 2) * sg_[m] + 8 * m * m * sg_[m - 1]) * I((m + 1) ** 2) % Q)
    Bq = [0, 2]
    for m in range(1, p - 1): Bq.append(((34 * m ** 3 + 51 * m * m + 27 * m + 5) * Bq[m] - m ** 3 * Bq[m - 1] + 2 * (2 * m + 1)) * I((m + 1) ** 3) % Q)
    Ssum = sum((2 * m + 1) * Bq[m] for m in range(p)) % Q; B = bmod(p)
    if (sg_[p - 1] - 7 * p * B * pow(48, -1, p * p)) % (p * p): b1 += 1
    if (Ssum - 4 * p * sg_[p - 1]) % p ** 3: b2 += 1
print('(5) sigma_{p-1} == 7pB/48 mod p^2 and sum_{m<p}(2m+1)B_m == 4p sigma_{p-1} mod p^3 at %d primes 11<=p<%d: failures %d, %d' % (n, hi, b1, b2))
Bx = [sum(comb(m, k) * comb(m + k, k) * s[k] for k in range(m + 1)) for m in range(20)]
print('(5) B_n forcing 2(2n+1), n<=18:', all((n + 1) ** 3 * Bx[n + 1] - (34 * n ** 3 + 51 * n * n + 27 * n + 5) * Bx[n] + n ** 3 * Bx[n - 1] == 2 * (2 * n + 1) for n in range(1, 19)),
      '; sum_{m<n}(2m+1)B_m = n^2 sum_k C(n-1,k)C(n+k,k)sigma_k/(k+1), n<=19:',
      all(sum((2 * m + 1) * Bx[m] for m in range(n)) == n * n * sum(comb(n - 1, k) * comb(n + k, k) * s[k] / (k + 1) for k in range(n)) for n in range(1, 20)))
