"""Row 4 (42k+5): the lower half without [Jha] (AG-free task 1; prop:halfsplitRow4, rem:halfsplitRow4).

S_p = sum_{k<p} (42k+5) a_k 64^{-k},  a_k = C(2k,k)^3/64^k,  h = (p-1)/2,  x = p/2,  C_s = binom(x, s).
  S_lo = sum_{k<=h},  S_hi = S_p - S_lo.
Exact identities checked at every prime 5 <= p < PMAX:
  (a) partial sums (lem:leg4032red(1) at m = h+1):  S_lo = 32 (h+1) C(p+1,h+1) 16^{-h-1} u,  u = sum_{s=0}^{p} C_s^2,
      and (h+1) C(p+1,h+1) = 2p C(p-1,h), so S_lo = 4p C(p-1,h) 16^{-h} u;
  (b) A := prod_{j=1}^{p-1} (1 - p/(2j)) = 2 C_p = (-1)^h C(p-1,h)/16^h;
  (c) Vandermonde sum_{s=0}^{p} C_s C_{p-s} = 1 and  4u = (2-A)^2 + 4 + 4 sum_{s=1}^{h} E_s^2,  E_s = C_s - C_{p-s};
      hence S_lo = (-1)^h p A ((2-A)^2 + 4 + 4 sum E_s^2).
Congruences:
  (d) Wolstenholme-type: H^(1)_{p-1} == 0 (p^2), H^(2)_{p-1} == 0 (p); for p >= 7: H^(3)_{p-1} == 0 (p^2), H^(4)_{p-1} == 0 (p),
      H^(4)_h == 0 (p);
  (e) A == 1 (p^3);  for p >= 7: A == 1 - p H_{p-1}/4 (p^5);
  (f) E_s == 0 (p^2) and E_s == (-1)^s p^2/(4 s^2) (p^3), 1 <= s <= h;
  (g) S_lo == 5 (-1/p) p (p^4)  [Van Hamme (K.2), Osburn-Zudilin];
      S_lo == (-1/p)(5p - (3/4) p^2 H_{p-1}) (p^6)  [Sun's (2.23) with n = 1];  also == (-1/p)(5p + p^4 B_{p-3}/4) (p^5);
  (h) full law: S_hi == -p^3 E_{p-3} and S_p == 5(-1/p)p - p^3 E_{p-3} (p^4);  (U3) of prop:halfsplitS2 recomputed:
      sum_{j<=h} (42j-5) 4096^j/(j^3 C(2j,j)^3) == -512 E_{p-3} (p).
Osburn-Zudilin's cut (J. Math. Anal. Appl. 433 (2016)), Guillera's pair with (1/2)_{-m} = 1/(1/2-m)_m and 1/m! = 0 for m < 0:
  F(n,k) = (84n^2-56nk+4k^2+52n-12k+5) (-1)^k (1/2)_n (1/2)_{n+k} (1/2)_{n-k}^2 / (16^n n!^2 (2n-k+1)!),
  G(n,k) = 64 n^2 (-1)^k (1/2)_n (1/2)_{n+k-1} (1/2)_{n-k}^2 / (16^n n!^2 (2n-k)!),
  (i) F(n,k-1) - F(n,k) = G(n+1,k) - G(n,k) symbolically (sympy, rational identity after division by G(n,k));
      exactly for 0 <= n, k < 14; F(n,0) = (42n+5) a_n 64^{-n};
  (j) exact cut S_lo = F(h,p) + sum_{k=1}^{p} G(h+1,k); F(h,p) == 6(-1/p)p and sum_k G(h+1,k) == -(-1/p)p (p^4).
Usage: python3 scripts/halfsplit_wz_row4.py [PMAX]   output: data/anomalous/outside/halfsplit_wz_row4.txt"""
import sys, os
from fractions import Fraction as Fr
from math import comb, factorial as fa
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def primes(a, b):
    s = bytearray([1]) * b
    s[0:2] = b'\x00\x00'
    for i in range(2, int(b ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(a, b) if s[i]]


def md(x, M):
    x = Fr(x)
    return x.numerator * pow(x.denominator, -1, M) % M


def poch(a, n):  # (a)_n for integer n of either sign
    r = Fr(1)
    if n >= 0:
        for i in range(n): r *= a + i
    else:
        for i in range(1, -n + 1): r /= a - i
    return r


def binx(x, s):
    r = Fr(1)
    for j in range(s): r = r * (x - j) / (j + 1)
    return r


def euler_mod(n, p):  # E_n mod p via sum_k C(n,2k) E_{2k} = 0 (n even >= 2)
    E = [1]
    for m in range(1, n // 2 + 1):
        E.append(-sum(comb(2 * m, 2 * k) * E[k] for k in range(m)) % p)
    return E[n // 2] % p


def bern_mod(n, p):  # B_n mod p for p-1 not dividing n: sum_{j<p} j^n == p B_n (mod p^2)
    return (sum(pow(j, n, p * p) for j in range(1, p)) % (p * p)) // p % p


def F(n, k):
    if 2 * n - k + 1 < 0: return Fr(0)
    return (Fr(84 * n * n - 56 * n * k + 4 * k * k + 52 * n - 12 * k + 5) * (-1) ** k * poch(Fr(1, 2), n)
            * poch(Fr(1, 2), n + k) * poch(Fr(1, 2), n - k) ** 2 / (16 ** n * fa(n) ** 2 * fa(2 * n - k + 1)))


def G(n, k):
    if 2 * n - k < 0 or n == 0: return Fr(0)
    return (Fr(64 * n * n) * (-1) ** k * poch(Fr(1, 2), n) * poch(Fr(1, 2), n + k - 1) * poch(Fr(1, 2), n - k) ** 2
            / (16 ** n * fa(n) ** 2 * fa(2 * n - k)))


def symbolic_check():
    import sympy as sp
    n, k = sp.symbols('n k')
    # ratios to G(n,k) as rational functions (Pochhammer shifts written out)
    P = lambda N, K: 84 * N ** 2 - 56 * N * K + 4 * K ** 2 + 52 * N - 12 * K + 5
    # G(n,k) = 64 n^2 (-1)^k (1/2)_n (1/2)_{n+k-1} (1/2)_{n-k}^2 / (16^n n!^2 (2n-k)!)
    # F(n,k)/G(n,k) = P(n,k) (n+k-1/2) / (64 n^2 (2n-k+1))
    rF = P(n, k) * (n + k - sp.Rational(1, 2)) / (64 * n ** 2 * (2 * n - k + 1))
    # F(n,k-1)/G(n,k): (1/2)_{n+k-1}/(1/2)_{n+k-1} = 1, (1/2)_{n-k+1}^2/(1/2)_{n-k}^2 = (n-k+1/2)^2, (2n-k)!/(2n-k+2)!, sign -1
    rFm = -P(n, k - 1) * (n - k + sp.Rational(1, 2)) ** 2 / (64 * n ** 2 * (2 * n - k + 2) * (2 * n - k + 1))
    # G(n+1,k)/G(n,k) = (n+1)^2/n^2 * (n+1/2)(n+k-1/2)(n-k+1/2)^2 / (16 (n+1)^2 (2n-k+2)(2n-k+1))
    rG1 = ((n + 1) ** 2 / n ** 2 * (n + sp.Rational(1, 2)) * (n + k - sp.Rational(1, 2)) * (n - k + sp.Rational(1, 2)) ** 2
           / (16 * (n + 1) ** 2 * (2 * n - k + 2) * (2 * n - k + 1)))
    return sp.simplify(rFm - rF - (rG1 - 1)) == 0


def main():
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    out = []
    pr = lambda s: (print(s), out.append(s))
    pr(__doc__.split('Usage')[0].rstrip())
    pr(f"\n(i) symbolic WZ relation: {symbolic_check()}")
    ex = all(F(n, k - 1) - F(n, k) == G(n + 1, k) - G(n, k) for n in range(14) for k in range(1, 14))
    f0 = all(F(n, 0) == Fr((42 * n + 5) * comb(2 * n, n) ** 3, 4096 ** n) for n in range(14))
    pr(f"    exact relation 0<=n<14, 1<=k<14: {ex};  F(n,0) = (42n+5) a_n 64^-n for n<14: {f0}")
    allok = ex and f0
    pr("\n   p  (a)  (b)  (c)  (d)  (e)  (f)  (g:p4) (g:p6) (g:p5) (h)  (j)")
    for p in primes(5, PMAX):
        h = (p - 1) // 2; x = Fr(p, 2); leg = 1 if p % 4 == 1 else -1
        terms = [Fr((42 * k + 5) * comb(2 * k, k) ** 3, 4096 ** k) for k in range(p)]
        Slo = sum(terms[:h + 1]); Sp = sum(terms); Shi = Sp - Slo
        C = [binx(x, s) for s in range(p + 1)]
        u = sum(c * c for c in C)
        a = (Slo == Fr(32 * (h + 1) * comb(p + 1, h + 1), 16 ** (h + 1)) * u
             and (h + 1) * comb(p + 1, h + 1) == 2 * p * comb(p - 1, h)
             and Slo == Fr(4 * p * comb(p - 1, h), 16 ** h) * u)
        A = Fr(1)
        for j in range(1, p): A *= 1 - Fr(p, 2 * j)
        b = A == 2 * C[p] == Fr((-1) ** h * comb(p - 1, h), 16 ** h)
        E = [None] + [C[s] - C[p - s] for s in range(1, h + 1)]
        c = (sum(C[s] * C[p - s] for s in range(p + 1)) == 1
             and 4 * u == (2 - A) ** 2 + 4 + 4 * sum(E[s] ** 2 for s in range(1, h + 1))
             and Slo == (-1) ** h * p * A * ((2 - A) ** 2 + 4 + 4 * sum(E[s] ** 2 for s in range(1, h + 1))))
        Hm = [None] + [sum(Fr(1, j ** m) for j in range(1, p)) for m in (1, 2, 3, 4)]
        H1 = Hm[1]
        d = md(Hm[1], p ** 2) == 0 and md(Hm[2], p) == 0
        if p >= 7:
            d = d and md(Hm[3], p ** 2) == 0 and md(Hm[4], p) == 0 and md(sum(Fr(1, j ** 4) for j in range(1, h + 1)), p) == 0
        e = md(A - 1, p ** 3) == 0 and (p < 7 or md(A - 1 + p * H1 / 4, p ** 5) == 0)
        f = all(md(E[s], p ** 2) == 0 and md(E[s] - Fr((-1) ** s * p * p, 4 * s * s), p ** 3) == 0 for s in range(1, h + 1))
        g4 = md(Slo - 5 * leg * p, p ** 4) == 0
        g6 = md(Slo - leg * (5 * p - Fr(3, 4) * p * p * H1), p ** 6) == 0
        g5 = p < 7 or (md(Slo - 5 * leg * p, p ** 5) // p ** 4 - leg * bern_mod(p - 3, p) * pow(4, -1, p)) % p == 0
        Ep = euler_mod(p - 3, p)
        U3 = sum(Fr((42 * j - 5) * 4096 ** j, j ** 3 * comb(2 * j, j) ** 3) for j in range(1, h + 1))
        hh = (md(Shi + p ** 3 * Ep, p ** 4) == 0 and md(Sp - 5 * leg * p + p ** 3 * Ep, p ** 4) == 0
              and (md(U3, p) + 512 * Ep) % p == 0)
        Fh = F(h, p); Gs = sum(G(h + 1, k) for k in range(1, p + 1))
        jj = Slo == Fh + Gs and md(Fh - 6 * leg * p, p ** 4) == 0 and md(Gs + leg * p, p ** 4) == 0
        row = [a, b, c, d, e, f, g4, g6, g5, hh, jj]
        allok = allok and all(row)
        pr(f"{p:4d}  " + "  ".join('ok ' if t else 'NO ' for t in row))
    pr(f"\nall checks pass: {allok}")
    path = os.path.join(ROOT, 'data', 'anomalous', 'outside', 'halfsplit_wz_row4.txt')
    with open(path, 'w') as fh:
        fh.write('\n'.join(out) + '\n')


if __name__ == '__main__':
    main()
