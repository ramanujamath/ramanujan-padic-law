"""WZ pairs cut at h = (p-1)/2 for Rows 11 and 13 (wave 4, task 1, round 2; prop:halfsplitWZ, rem:halfsplitWZ).

Row 11: S_p = sum_{k<p} (20k+3) a_k (-1/4)^k, a_k = (1/2)_k(1/4)_k(3/4)_k/k!^3 (s=4).
  WZ pair (Zudilin, JNT 129 (2009), proof of Thm 3, from Guillera), with G normalized by 2^(4n-5):
    F(n,k) = (-1)^(n+k) (20n-2k+3) (1/2)_n (1/2)_{2n+k} / (16^n n!^2 (n-k)! (1/2)_k^2),
    G(n,k) = (-1)^(n+k) (1/2)_n (1/2)_{2n+k-1} / (2^(4n-5) (n-1)!^2 (n-k)! (1/2)_k^2),
    F(n,k-1) - F(n,k) = G(n+1,k) - G(n,k)        [checked symbolically below, as a rational identity]
  Checks at every prime 5 <= p < PMAX:
    (a) exact: S_lo = F(h,h) + sum_{k=1}^h G(h+1,k),  S_hi = sum_{h<n<p} F(n,h) + sum_{k=1}^h (G(p,k) - G(h+1,k));
    (b) v_p F(n,h) >= 3 (h<n<p), v_p G(p,k) >= 3, v_p G(h+1,k) = 2 (1<=k<=h);
    (c) termwise G(h+1,k)/p^2 == (-1)^(h+1) / (2(h+1-k)) (mod p);  H_h == -2 q_p(2) (mod p);
    (d) S_hi/p^2 == -(-1/p) q_p(2) (mod p)  (P_2 = -q_2 of Table tab:halfsplit), S_lo == (-1/p)(3p + p^2 q_p(2)) (mod p^3).
  Round 3 (the p^3 digit, prop:halfsplitWZ in its mod-p^4 form), at every prime 5 <= p < PMAX:
    (e) F(h,h) = 3 (3p-2)! / (16^(p-1) (3h)! h! (p-1)!) exactly; C(3p,p) == 3 (mod p^3) (Jacobsthal);
        C(2p-2,h) = (-1)^h (h+1) prod_{i=2}^{h+1} (1 - 2p/i) exactly; Lehmer H_h == -2q + p q^2 (mod p^2), H^(2)_h == 0 (mod p);
        F(h,h) == 3 (-1/p) p (mod p^4);
    (f) termwise mod p^4: G(h+1,k) == K (1 + 2p O_k + (p/2)(H_h - H_{h-k})) / (h+1-k),  O_k = sum_{i<k} 1/(2i+1),
        K = (-1)^(h+1) (p^2/2) C(p-1,h)^2 (1 + (p/2) H_h) / 16^(p-1) == (-1)^(h+1) (p^2/2)(1 + (p/2)H_h)  (Morley);
        sum_{j=1}^h (1/j) sum_{i=0}^{h-j} 1/(2i+1) == -(H_h^2 + H^(2)_h)/4 (mod p);
        sum_k G(h+1,k) == (-1/p) p^2 q_p(2) / 2^(p-1) (mod p^4);
    (g) S_lo == (-1/p) p (4 - 2^(1-p)) (mod p^4);  S_hi == -(-1/p) p (1 - 2^(1-p)) + 3 p^3 E_{p-3} (mod p^4)  [6 L(3-p,chi_-4) = 3 E_{p-3}];
    (h) observed: sum_{h<n<p} F(n,h) == 0 and sum_k G(p,k) == 3 p^3 E_{p-3} (mod p^4).
Row 13: S_p = sum (28k+3) a_k (-1/48)^k.  Guillera's pair (Ramanujan J. 22 (2010), summand and R for ratio -1/48),
  normalized here: B(n,k) = (-1/48)^n (1/2-k)_n (1/2+3k)_n (1/4)_n (3/4)_n / ((1/2)_n n! (1+k)_n^2) * (1/6)_k (5/6)_k / k!^2,
  G = B ((28n+3)(2n+1) + k(40n+18))/(2n+1), F = B 128 n (4n-1) / (9 (2n-2k-1)),  G(n,k+1) - G(n,k) = F(n+1,k) - F(n,k).
  For every K: S_hi = sum_{h<n<p} G(n,K) - sum_{k<K} (F(p,k) - F(h+1,k)); valuations of the three pieces are printed
  (none is == 0 mod p^2 for the K tried, so the pair gives no p^2 digit).
Usage: python3 scripts/halfsplit_wz_row11.py [PMAX]   output: data/anomalous/outside/halfsplit_wz_row11.txt"""
import sys, os
from fractions import Fraction as Fr
from math import factorial as fa, comb, prod
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from halfsplit_lit_check import halves, primes, jacobi, md
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def rf(a, m):
    r = Fr(1)
    for i in range(m): r *= a + i
    return r
H = Fr(1, 2)
def F11(n, k):
    if n < k or n < 0: return Fr(0)
    return Fr((-1) ** (n + k) * (20 * n - 2 * k + 3)) * rf(H, n) * rf(H, 2 * n + k) / (Fr(16) ** n * fa(n) ** 2 * fa(n - k) * rf(H, k) ** 2)
def G11(n, k):
    if n < k or n < 1: return Fr(0)
    return Fr((-1) ** (n + k)) * rf(H, n) * rf(H, 2 * n + k - 1) / (Fr(2) ** (4 * n - 5) * fa(n - 1) ** 2 * fa(n - k) * rf(H, k) ** 2)

def B13(n, k):
    return (Fr(-1, 48) ** n * rf(H - k, n) * rf(H + 3 * k, n) * rf(Fr(1, 4), n) * rf(Fr(3, 4), n)
            / (rf(H, n) * fa(n) * rf(Fr(1 + k), n) ** 2) * rf(Fr(1, 6), k) * rf(Fr(5, 6), k) / fa(k) ** 2)
def G13(n, k): return B13(n, k) * Fr((28 * n + 3) * (2 * n + 1) + k * (40 * n + 18), 2 * n + 1)
def F13(n, k): return B13(n, k) * Fr(128 * n * (4 * n - 1), 9 * (2 * n - 2 * k - 1))

def vp(x, p):
    if x == 0: return 99
    v = 0; a, b = x.numerator, x.denominator
    while a % p == 0: a //= p; v += 1
    while b % p == 0: b //= p; v -= 1
    return v
def q2(p): return (pow(2, p - 1, p * p) - 1) // p % p

def symbolic_check():
    import sympy as sp
    n, k = sp.symbols('n k'); a = k + 2 * n - sp.Rational(1, 2); half = sp.Rational(1, 2)
    # ratios to F(n,k): F(n,k-1)/F, G(n+1,k)/F, G(n,k)/F as rational functions (Pochhammer quotients written out)
    rF = -(20 * n - 2 * k + 5) * (k - half) ** 2 / ((20 * n - 2 * k + 3) * (n - k + 1) * a)
    rG1 = -2 * (n + half) * (2 * n + k + half) / ((20 * n - 2 * k + 3) * (n - k + 1))
    rG0 = 32 * n ** 2 / ((20 * n - 2 * k + 3) * a)
    # check the three ratios against the definitions at sample points, then the identity symbolically
    for nn in range(1, 6):
        for kk in range(1, nn + 1):
            f = F11(nn, kk)
            assert F11(nn, kk - 1) / f == Fr(str(rF.subs({n: nn, k: kk})))
            assert G11(nn + 1, kk) / f == Fr(str(rG1.subs({n: nn, k: kk})))
            assert G11(nn, kk) / f == Fr(str(rG0.subs({n: nn, k: kk})))
    return sp.simplify(rF - 1 - rG1 + rG0) == 0

def euler_mod(p):
    """E_{p-3} mod p (Euler numbers, E_0 = 1, sum_{j even} C(m,j) E_j = 0 for even m > 0)."""
    n = p - 3; Es = [0] * (n + 1); Es[0] = 1
    for m in range(2, n + 1, 2):
        Es[m] = -sum(comb(m, j) * Es[j] for j in range(0, m, 2)) % p
    return Es[n] % p

def round3(p):
    h = (p - 1) // 2; M = p ** 4; chi = jacobi(-1, p); q = (pow(2, p - 1, p ** 3) - 1) // p
    Hh = sum(Fr(1, j) for j in range(1, h + 1)); H2 = sum(Fr(1, j * j) for j in range(1, h + 1))
    Fhh = F11(h, h)
    e = (Fhh == Fr(3 * fa(3 * p - 2), 16 ** (p - 1) * fa(3 * h) * fa(h) * fa(p - 1)) and comb(3 * p, p) % p ** 3 == 3
         and comb(2 * p - 2, h) == (-1) ** h * (h + 1) * prod(Fr(i - 2 * p, i) for i in range(2, h + 2))
         and (md(Hh, p * p) - (-2 * q + p * q * q)) % (p * p) == 0 and md(H2, p) == 0
         and (md(Fhh, M) - 3 * chi * p) % M == 0)
    K = Fr((-1) ** (h + 1) * p * p, 2) * comb(p - 1, h) ** 2 * (1 + Fr(p, 2) * Hh) / Fr(16) ** (p - 1)
    Hs = [sum(Fr(1, j) for j in range(1, m + 1)) for m in range(h + 1)]
    f1 = all((md(G11(h + 1, k), M) - md(K * (1 + 2 * p * sum(Fr(1, 2 * i + 1) for i in range(k)) + Fr(p, 2) * (Hh - Hs[h - k])) / (h + 1 - k), M)) % M == 0
             for k in range(1, h + 1))
    f2 = (md(K, M) - md(Fr((-1) ** (h + 1) * p * p, 2) * (1 + Fr(p, 2) * Hh), M)) % M == 0
    osum = sum(Fr(1, j) * sum(Fr(1, 2 * i + 1) for i in range(h - j + 1)) for j in range(1, h + 1))
    f3 = (md(osum, p) - md(-(Hh * Hh + H2) / 4, p)) % p == 0
    SG = sum(G11(h + 1, k) for k in range(1, h + 1))
    f4 = (md(SG, M) - md(chi * p * p * Fr(q, 2 ** (p - 1)), M)) % M == 0
    lo, hi = halves(11, p, 4); E = euler_mod(p)
    g = (lo - md(chi * p * (4 - Fr(1, 2 ** (p - 1))), M)) % M == 0 and (hi - md(-chi * p * (1 - Fr(1, 2 ** (p - 1))), M) - 3 * p ** 3 * E) % M == 0
    A = sum(F11(n, h) for n in range(h + 1, p)); B = sum(G11(p, k) for k in range(1, h + 1))
    hh = md(A, M) == 0 and (md(B, M) - 3 * p ** 3 * E) % M == 0
    return e, f1 and f2 and f3 and f4, g, hh

def main():
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    out = []; P = out.append
    P(f"halfsplit_wz_row11.py PMAX={PMAX}")
    P(f"Row 11 WZ relation F(n,k-1)-F(n,k) = G(n+1,k)-G(n,k): symbolic {symbolic_check()}; "
      f"exact for n,k<12: {all(F11(n,k-1)-F11(n,k)==G11(n+1,k)-G11(n,k) for n in range(12) for k in range(1,12))}")
    cnt = {x: 0 for x in 'abcd'}; ps = primes(5, PMAX)
    for p in ps:
        h = (p - 1) // 2; M = p ** 3; chi = jacobi(-1, p)
        Slo = sum(F11(n, 0) for n in range(h + 1)); Shi = sum(F11(n, 0) for n in range(h + 1, p))
        Gh = [G11(h + 1, k) for k in range(1, h + 1)]; Gp = [G11(p, k) for k in range(1, h + 1)]
        a = Slo == F11(h, h) + sum(Gh) and Shi == sum(F11(n, h) for n in range(h + 1, p)) + sum(Gp) - sum(Gh)
        b = all(vp(F11(n, h), p) >= 3 for n in range(h + 1, p)) and all(vp(g, p) >= 3 for g in Gp) and all(vp(g, p) == 2 for g in Gh)
        Hh = sum(Fr(1, j) for j in range(1, h + 1))
        c = all((md(Gh[k - 1] / p ** 2, p) - md(Fr((-1) ** (h + 1), 2 * (h + 1 - k)), p)) % p == 0 for k in range(1, h + 1)) \
            and (md(Hh, p) + 2 * q2(p)) % p == 0
        lo, hi = halves(11, p, 3)
        assert lo == md(Slo, M) and hi == md(Shi, M)
        d = (hi // p ** 2 + chi * q2(p)) % p == 0 and (lo - chi * (3 * p + p * p * q2(p))) % M == 0
        for x, y in zip('abcd', (a, b, c, d)): cnt[x] += y
    n = len(ps)
    P(f"Row 11 at all primes 5 <= p < {PMAX} ({n}): (a) exact split identities {cnt['a']}/{n}; (b) valuations {cnt['b']}/{n}; "
      f"(c) termwise G(h+1,k)/p^2 and H_h == -2q_2: {cnt['c']}/{n}; (d) S_hi/p^2 == -(-1/p)q_2, S_lo == (-1/p)(3p+p^2 q_2) mod p^3: {cnt['d']}/{n}")
    r3 = [round3(p) for p in ps]
    P(f"Row 11, p^3 digit, at all primes 5 <= p < {PMAX} ({n}): (e) F(h,h) closed form, Jacobsthal, C(2p-2,h) product, Lehmer, F(h,h) == 3(-1/p)p mod p^4: "
      f"{sum(x[0] for x in r3)}/{n}; (f) termwise G(h+1,k) mod p^4, K, the odd-harmonic sum, sum G(h+1,k) == (-1/p)p^2 q/2^(p-1) mod p^4: {sum(x[1] for x in r3)}/{n}; "
      f"(g) S_lo == (-1/p)p(4-2^(1-p)), S_hi == -(-1/p)p(1-2^(1-p)) + 3p^3 E_(p-3) mod p^4: {sum(x[2] for x in r3)}/{n}; "
      f"(h) observed sum F(n,h) == 0, sum G(p,k) == 3p^3 E_(p-3) mod p^4: {sum(x[3] for x in r3)}/{n}")
    # Row 13
    P(f"Row 13 Guillera pair: G(n,k+1)-G(n,k) = F(n+1,k)-F(n,k) exact for n,k<10: "
      f"{all(G13(n,k+1)-G13(n,k)==F13(n+1,k)-F13(n,k) for n in range(10) for k in range(10))}; F(0,k)=0: {all(F13(0,k)==0 for k in range(10))}; "
      f"G(n,0) = (28n+3) a_n (-1/48)^n: {all(G13(n,0)==(28*n+3)*rf(H,n)*rf(Fr(1,4),n)*rf(Fr(3,4),n)/fa(n)**3*Fr(-1,48)**n for n in range(12))}")
    P("Row 13: v_p of sum_{h<n<p} G(n,K), sum_{k<K} F(p,k), sum_{k<K} F(h+1,k)  (S_hi has v_p = 2):")
    for p in [29, 31, 37, 41, 43]:
        h = (p - 1) // 2; Shi = sum(G13(n, 0) for n in range(h + 1, p)); row = []
        for K in sorted({1, 2, (p - 1) // 6, (p + 1) // 6, (p - 1) // 4, (p + 1) // 4, h, h + 1, p - 1, p}):
            A = sum(G13(n, K) for n in range(h + 1, p)); Fp = sum(F13(p, k) for k in range(K)); Fh = sum(F13(h + 1, k) for k in range(K))
            assert A - Fp + Fh == Shi
            row.append(f"K={K}:({vp(A,p)},{vp(Fp,p)},{vp(Fh,p)})")
        P(f"  p={p} v(S_hi)={vp(Shi,p)}  " + " ".join(row))
    txt = "\n".join(out); print(txt)
    open(os.path.join(ROOT, 'data', 'anomalous', 'outside', 'halfsplit_wz_row11.txt'), 'w').write(txt + "\n")

if __name__ == '__main__':
    main()
