# WZ-pair scan (C)

Searches for WZ pairs F = P(n,k) H(n,k), G = Q(n,k)/D(n,k) H(n,k) with
F(n,k-1) - F(n,k) = G(n+1,k) - G(n,k) and F(n,0) = (alpha + beta n) H(n,0),
for kernels H = z^n x^k prod (b)_{s n + t k}^e that terminate in k (a factor 1/(n-k)!).
The k-geometric factor x is a free unknown (linearized), P has degree 2 (wz.c, wz3.c) or 3 (wz2.c),
Q degree 3 (resp. 4), D one linear factor taken from the kernel. Arithmetic modulo 2^61-1 at random points;
a hit must then be checked exactly (as in scripts/leg32_576_wz_proof.py).

    gcc -O2 -o wz wz.c
    ./wz FAM zn zd alpha beta [kmaxnz] [part] [nparts]

FAM = 32 (good side (1/2)^3/(1)^3) or 54 ((1/2)(1/3)(2/3)/(1)^3), z = zn/zd the hypergeometric argument,
kmaxnz = number of k-only Pochhammer factors (bases 1/2,1/3,2/3,1,1/4,3/4,1/6,5/6, exponent +-1).
- wz.c: per base exponents of (b)_{n+k}, (b)_{n-k} in [-1,2].
- wz2.c: as wz.c, degree-3 P, plus pairs (b)_{2n+tk}^e (b)_{2n+t'k}^{-e} (b = 1/2, 1).
- wz3.c: per base exponents in {0,1} (resp. {-1,0}, {-1,-2} for b = 1) of (b)_{n+tk}, t = -1, 1, 2.
Recovers the pairs of thm:leg192 (32 1 4 1 6 1) and thm:leg576 (32 -1 8 1 6 1) in 0.1 s.

wz_cutoff.c (2026-12-20): wz.c without the termination condition (kernels need not contain 1/(n-k)!), for pairs
that are cut off modulo p as in lem:leg4032red and lem:leg1836red; kernels with no k-dependence are skipped.
Run with up to two k-only factors for Leg54 at 108w0 = 1/2 (1+6k), -9/16 (1+5k), 2/27 (2+15k):
31,967,227 candidates each, no pair (data/anomalous/outside/wz_scan/cutoff_summary.txt).
