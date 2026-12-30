"""Published lower-half (half-truncation) supercongruences versus the half laws of Rows 5-36 (wave 4, task 1).

Rows: Table tab:series of the main paper, S_p = sum_{k<p} (A k + B) a_k z^k, a_k = (1/2)_k (1/s)_k (1-1/s)_k / k!^3,
split at h = (p-1)/2 into S_lo (k <= h) and S_hi (h < k < p), as in Observation obs:halfsplit / obs:halfsplitL1.
Terms are computed exactly modulo p^4 with their p-adic valuations (no rounding).

Checks, at every admissible prime 19 <= p < PMAX (default 400; admissible as in halfsplit_survey.py):
  [GZ]   Row 12 (s=4, z=1/9, (8k+1)): Guo-Zudilin, Adv. Math. 346 (2019) 329-358, eq. (3) (= Theorem 1.1, eq. (6), q->1, n=p):
         sum_{k<=(p-1)/2} C(4k,2k)C(2k,k)^2 (8k+1)/(2^{8k}3^{2k}) == p (-3/p)  (mod p^3);  also their eq. (2) (k<p).
         The summand is (8k+1) a_k 9^-k termwise (a_k = C(4k,2k)C(2k,k)^2/256^k for s=4); checked termwise for k<p.
  [HI]   Consequence: S_hi == 0 (mod p^3) for Row 12 (the p^2 digit P_2 = 0 of Table tab:halfsplit).
  [MID]  Consequence via Lemma lem:halfmid (S_top == 0 mod p^3 for s=4): the truncated Clausen-square sum
         sum_{n<=N} (1 - 8(a+n)) (a)_n^3 9^n / (n! (a+1/2)_n (2a)_n) == 0 (mod p),  a in {1/4,3/4}, a == J+1, N = h-J-1.
  [P2=0] For every row 5-36: whether S_lo == B chi(p) p (mod p^3), i.e. whether a published congruence of the usual
         shape "half sum == B p (D/p) (mod p^3)" can hold at all.  Only Row 12 (and Rows 1-4) pass.
  [JHA]  Sanity: S_p == B chi(p) p (mod p^3) for every row (main theorem of the main paper).
Usage: python3 scripts/halfsplit_lit_check.py [PMAX]      output: data/anomalous/outside/halfsplit_lit_check.txt"""
import sys, os
from fractions import Fraction as F
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# Row: (s, A, B, z, D of chi, c)  -- same tuples as scripts/halfsplit_survey.py and scripts/halfsplit_levelone.py
ROWS = {
 1: (2, 4, 1, F(-1), -4, F(2)),        2: (2, 6, 1, F(1, 4), -4, F(-2)),     3: (2, 6, 1, F(-1, 8), -8, F(1)),
 4: (2, 42, 5, F(1, 64), -4, F(-2)),   5: (3, 5, 1, F(-9, 16), -3, F(5, 2)), 6: (3, 6, 1, F(1, 2), -3, F(-15, 4)),
 7: (3, 15, 2, F(2, 27), -4, F(-20, 9)), 8: (3, 33, 4, F(4, 125), -3, F(-78, 25)), 9: (3, 51, 7, F(-1, 16), -3, F(15, 2)),
 10: (3, 9, 1, F(-1, 80), -15, F(1, 4)), 11: (4, 20, 3, F(-1, 4), -4, F(6)), 12: (4, 8, 1, F(1, 9), -3, F(-15, 8)),
 13: (4, 28, 3, F(-1, 48), -3, F(15, 8)), 14: (4, 10, 1, F(1, 81), -8, F(-1, 3)), 15: (4, 7, 1, F(32, 81), -4, F(-10, 3)),
 16: (4, 65, 8, F(-256, 3969), -7, F(20, 3)), 17: (4, 260, 23, F(-1, 324), -4, F(10, 3)),
 18: (4, 40, 3, F(1, 2401), -3, F(-45, 392)), 19: (4, 280, 19, F(1, 9801), -11, F(-5, 24)),
 20: (4, 26390, 1103, F(1, 99 ** 4), -8, F(-5, 1089)), 21: (4, 21460, 1123, F(-1, 882 ** 2), -4, F(50, 147)),
 22: (4, 644, 41, F(-1, 25920), -20, F(1, 6)), 23: (3, 615, 53, F(-1, 1024), -3, F(15, 4)),
 24: (3, 165, 13, F(-1, 3024), -7, F(5, 18)), 25: (3, 14151, 827, F(-1, 250000), -3, F(39, 50)),
 26: (6, 63, 8, F(-64, 125), -15, F(20)),            27: (6, 28, 3, F(27, 125), -20, F(-15, 2)),
 28: (6, 154, 15, F(-27, 512), -8, F(15)),           29: (6, 11, 1, F(4, 125), -15, F(-5, 8)),
 30: (6, 63, 5, F(8, 1331), -132, F(-5, 4)),         31: (6, 342, 25, F(-1, 512), -24, F(5, 2)),
 32: (6, 506, 31, F(-9, 64000), -120, F(5, 12)),     33: (6, 133, 8, F(64, 614125), -255, F(-5, 81)),
 34: (6, 5418, 263, F(-1, 512000), -15, F(5, 64)),   35: (6, 261702, 10177, F(-1, 85184000), -1320, F(5, 104)),
 36: (6, 545140134, 13591409, F(-1728, 640320 ** 3), -40020, F(5, 36992)),
}

def primes(a, b):
    s = bytearray([1]) * b; s[0:2] = b'\x00\x00'
    for i in range(2, int(b ** .5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(a, b) if s[i]]

def jacobi(a, n):
    a %= n; r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5): r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3: r = -r
        a %= n
    return r if n == 1 else 0

def md(x, M): x = F(x); return x.numerator * pow(x.denominator, -1, M) % M

def admissible(row, p):
    s, A, B, z, D, c = ROWS[row]
    bad = [6, z.numerator, z.denominator, (1 - z).numerator, (1 - z).denominator, A, B, D, c.numerator, c.denominator]
    return all(x % p for x in bad)

def terms(row, p, M=4):
    """[(k, v_k, u_k)] with (A k + B) a_k z^k = p^v_k u_k, u_k a unit known mod p^(M+3); exact p-adic bookkeeping."""
    s, A, B, z, D, c = ROWS[row]
    W = p ** (M + 3); v, u = 0, 1; out = []
    zz = md(z, W)
    for k in range(p):
        w = A * k + B; vw = 0
        while w % p == 0: w //= p; vw += 1
        out.append((k, v + vw, u * w % W))
        if k == p - 1: break
        # a_{k+1} z / a_k = (2k+1)(sk+1)(sk+s-1) z / (2 s^2 (k+1)^3)
        for f in (2 * k + 1, s * k + 1, s * k + s - 1):
            while f % p == 0: f //= p; v += 1
            u = u * f % W
        u = u * zz * pow(2 * s * s * (k + 1) ** 3, -1, W) % W
    return out

def halves(row, p, M=4):
    PM = p ** M; h = (p - 1) // 2; lo = hi = 0
    for k, v, u in terms(row, p, M):
        if v >= M: continue
        t = p ** v * u % PM
        if k <= h: lo += t
        else: hi += t
    return lo % PM, hi % PM

def a_mid_sum(p):
    """[MID] for Row 12: sum_{n<=N} (B - A(a+n)) (a)_n^3 z^-n / (n! (a+1/2)_n (2a)_n) mod p, A=8, B=1, z=1/9."""
    s, A, B = 4, 8, 1; h = (p - 1) // 2; J = p // s; N = h - J - 1
    a = F(1, 4) if (4 * (J + 1)) % p == 1 else F(3, 4)
    assert (md(a, p) - (J + 1)) % p == 0
    tot = 0; t = F(1)
    for n in range(N + 1):
        tot += (B - A * (a + n)) * t * 9 ** n
        t = t * (a + n) ** 3 / ((n + 1) * (a + F(1, 2) + n) * (2 * a + n))
    return md(tot, p), N, a

def main():
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    ps_all = [p for p in primes(19, PMAX)]
    out = []; P = out.append
    P(f"halfsplit_lit_check.py  PMAX={PMAX}  (all admissible primes 19 <= p < {PMAX})")
    # Guo-Zudilin, Row 12
    from math import comb
    ok = {'GZ_term': 0, 'GZ3': 0, 'GZ2': 0, 'HI': 0, 'MID': 0}; n12 = 0
    for p in ps_all:
        if not admissible(12, p): continue
        n12 += 1; M3 = p ** 3
        # termwise identity (8k+1) C(4k,2k)C(2k,k)^2/(2^8 3^2)^k == (8k+1) a_k z^k  (k<p, as rationals mod p^3 where p-integral)
        tw = all(F((8 * k + 1) * comb(4 * k, 2 * k) * comb(2 * k, k) ** 2, 2304 ** k) ==
                 (8 * k + 1) * F(comb(4 * k, 2 * k) * comb(2 * k, k) ** 2, 256 ** k) * F(1, 9) ** k for k in range(p))
        ok['GZ_term'] += tw
        lo, hi = halves(12, p, 4); chi = jacobi(-3, p)
        gz3 = sum((8 * k + 1) * md(F(comb(4 * k, 2 * k) * comb(2 * k, k) ** 2, 2304 ** k), M3) for k in range((p - 1) // 2 + 1)) % M3
        gz2 = sum((8 * k + 1) * md(F(comb(4 * k, 2 * k) * comb(2 * k, k) ** 2, 2304 ** k), M3) for k in range(p)) % M3
        ok['GZ3'] += (gz3 - chi * p) % M3 == 0 and (gz3 - lo) % M3 == 0
        ok['GZ2'] += (gz2 - chi * p) % M3 == 0
        ok['HI'] += hi % M3 == 0
        m, N, a = a_mid_sum(p); ok['MID'] += m == 0
    P(f"Row 12 [Guo-Zudilin (2),(3)]: admissible primes {n12}; termwise identity {ok['GZ_term']}/{n12}; "
      f"(3) half sum == chi_-3(p) p mod p^3 and == S_lo: {ok['GZ3']}/{n12}; (2) full sum: {ok['GZ2']}/{n12}")
    P(f"Row 12 consequences: S_hi == 0 mod p^3: {ok['HI']}/{n12};  [MID] truncated Clausen-square sum == 0 mod p: {ok['MID']}/{n12}")
    # Row 12 also at the small primes (the conditions on c, D of the survey are not needed for (2), (3), [MID])
    sm = [p for p in primes(5, PMAX) if p > 3]; okS = 0
    for p in sm:
        lo, hi = halves(12, p, 3); okS += (hi % p ** 3 == 0) and (lo - jacobi(-3, p) * p) % p ** 3 == 0 and a_mid_sum(p)[0] == 0
    P(f"Row 12 at all primes 5 <= p < {PMAX}: S_lo == chi_-3(p) p, S_hi == 0 mod p^3 and [MID]: {okS}/{len(sm)}")
    # S_hi/p^3 mod p for Row 12 (the p^3 digit; not ==0 in general)
    ex = []
    for p in ps_all[:8]:
        if admissible(12, p): ex.append((p, halves(12, p, 4)[1] // p ** 3 % p))
    P(f"Row 12: S_hi/p^3 mod p (not 0: P_2 = 0 is the whole content of the mod-p^3 result): {ex}")
    # [P2=0] and [JHA] for all rows
    P("Row  s   #p   S_p==B chi p (mod p^3)   S_lo==B chi p (mod p^3)   [S_hi/p^2 mod p, first primes]")
    for row in sorted(ROWS):
        s, A, B, z, D, c = ROWS[row]
        ps = [p for p in ps_all if admissible(row, p)]
        nj = nz = 0; ex = []
        for p in ps:
            lo, hi = halves(row, p, 3); M3 = p ** 3; chi = jacobi(D, p)
            nj += (lo + hi - B * chi * p) % M3 == 0
            nz += (lo - B * chi * p) % M3 == 0
            if len(ex) < 4: ex.append((p, hi // p ** 2 % p))
        P(f"{row:3d}  {s}  {len(ps):3d}   {nj:3d}/{len(ps):<3d}                 {nz:3d}/{len(ps):<3d}                 {ex}")
    txt = "\n".join(out); print(txt)
    fn = os.path.join(ROOT, 'data', 'anomalous', 'outside', 'halfsplit_lit_check.txt')
    open(fn, 'w').write(txt + "\n")

if __name__ == '__main__':
    main()
