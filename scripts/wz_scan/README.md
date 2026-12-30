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

wzg2.c (2026-12-28): Guillera's ansatz (Ramanujan J. 22 (2010), Sect. 3): G = z^n y^k B R, R = [(a+bn)Pr(n,0)+kU]/Pr,
F = z^n y^k B nV/Qs, with B = phi(k) prod (c)_{sn+tk}/(c)_{tk}, Pr/Qs read off from the ratios of B (qmode 1: Qs keeps only
factors involving n), y free (linearized). Six kernel configurations (C1: (1/2)(1/3)(2/3)/(1)^3 with shifts; C2, C3: plus a
balanced pair (1/2)/(1/2) or (1)/(1); C4: (1/2)^2(1/3)(2/3)/((1)_{2n}(1)^2); C7: (1)_{3n}; C9: (1)_{2n}), shifts t in [-3,3],
eleven k-factors phi. Recovers Guillera's s=1/3 pairs at z=1/2 (6n+1), -1/16 (51n+7) and -9/16 (5n+1), the last one in
single-kernel mode (WZC=1 WZT=-1,1,1,0,1,3,3,0).
    gcc -O3 -o wzg2 wzg2.c;  WZD0=1 ./wzg2 zn zd a b part nparts maxdeg T confmask phimask qmode smax
At z=-1/80 (9n+1, the Leg54 good side at 1/8748): 2,803,188 kernels, 22,215,908 tests (minimal degrees), no pair
other than the trivial ones whose k-dependence cancels (71 min on 2 cores).
wz4.c: wz_cutoff.c with shifts in [-2,2]; at z=-1/80 only the trivial pure-shift pair.

wz5.c (2026-12-30, wave 5 task 2): terminating kernels (a factor 1/(n-k)!) with slots (b)_{s n + t k}, s in {1,2,3},
t in [-1,1] (s=1) or [-2,2] (s=2,3), several representations of the half-split rows' terms (REP 21, 31, 32, 41, 42, 61),
k-only factors (b)_k^e with |e| <= 2 (at most two bases). Recovers Zudilin's pair for Row 11 (REP 42, z=-1/4, 3+20k) and
finds a new one for Row 12 (REP 42, z=1/9, 1+8k; lem:halfsplitWZ12). Rows 5-35: no other non-trivial pair
(data/anomalous/outside/wz_scan/wz5_halfsplit_rows.txt).
    gcc -O3 -o wz5 wz5.c;  ./wz5 REP zn zd alpha beta [kmaxnz]
