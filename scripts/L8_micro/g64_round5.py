# (G64) round 5 (2026-12-30, brief notes/handoff_2026-12-30d_2_G64_round5.md).
# (X) The two binomial sums of obs:L8SAX (X_p/p mod p), at x=-36:
#   B1(p) = sum_{n=1}^m C(n-1,m-n)(4n+m)(-36)^n/C(m+n,m+1)          (p=4m+1)
#   B3(p) = sum_{n=2}^m (n-1)C(n-2,m-n)(4n+m+1)(-36)^n/C(m+n+1,m+2)  (p=4m+3)
#  (1) reindexing n=m-k: modulo p the k-th term is (term at n=m) * b_k, where
#      b_k = (16k+5)(1/2)_k(5/8)_k(9/8)_k/(5 k!(5/4)_k^2 9^k)   (p==1),  k <= K=floor((m-1)/2)
#      b_k = (16k+11)(1/2)_k(11/8)_k(15/8)_k/(11 k!(7/4)_k^2 9^k) (p==3), k <= K=floor((m-2)/2)
#      [proved: term ratios]; checked termwise;
#  (2) sum_{k<=K} b_k == 0 (mod p), p>=13  [numerical, = X_p == 0; at p=11 the term n=m is == 0 and X_p == 0 trivially];
#  (3) the infinite sums: sum_k 5 b_k = 972^(1/4), sum_k 11 b_k = 81 sqrt2/(7*3^(1/4))  [numerical, 50 digits];
#  (4) composite moduli 4m+1 with m=11,12: B1 /= 0 (primality needed);
#  (5) B1, B3 as polynomials in x over F_p: 0 and -36 are roots at every prime; the other factors vary (max degree printed).
# (Y) Y_p == -q_p(2)/2 (mod p), and the identity
#      Y_p == -qt2/2 + p(3/8 q2^2 - [p==3]G/32) - (p/2)(Yhat + q2^2/4 - 2 Sigma_A (S_A/p - L_A))  (mod p^2)
#  with Yhat = g'(0) mod p from the C-family recurrence (scripts/conjB_d2/l8_yhat_modp.py) and the proved T_1 law.
import sys
from fractions import Fraction as Fr
from math import comb
from sympy import primerange, euler
import flint
sys.path.insert(0, __file__.rsplit('/', 1)[0]); sys.path.insert(0, __file__.rsplit('/', 2)[0]+'/conjB_d2')
from g64_gamma_split import pieces, red, gam
def rf(a, k):
    r = Fr(1)
    for i in range(k): r *= a+i
    return r
def nterm(p, n):
    if p % 4 == 1:
        m = (p-1)//4
        return 0 if m-n > n-1 else Fr(comb(n-1, m-n)*(4*n+m)*(-36)**n, comb(m+n, m+1))
    m = (p-3)//4
    return 0 if (n < 2 or m-n > n-2) else Fr((n-1)*comb(n-2, m-n)*(4*n+m+1)*(-36)**n, comb(m+n+1, m+2))
def bk(p, k):
    if p % 4 == 1: return Fr(16*k+5, 5)*rf(Fr(1, 2), k)*rf(Fr(5, 8), k)*rf(Fr(9, 8), k)/(rf(Fr(1), k)*rf(Fr(5, 4), k)**2*9**k)
    return Fr(16*k+11, 11)*rf(Fr(1, 2), k)*rf(Fr(11, 8), k)*rf(Fr(15, 8), k)/(rf(Fr(1), k)*rf(Fr(7, 4), k)**2*9**k)
def K(p): m = p//4; return (m-1)//2 if p % 4 == 1 else (m-2)//2
if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    n = c1 = c2 = c5 = mx = 0
    for p in primerange(11, PMAX):
        m = p//4; n += 1; a0 = nterm(p, m)
        ok = all(red(nterm(p, m-k), p) == red(a0*bk(p, k), p) for k in range(K(p)+1)) and all(nterm(p, m-k) == 0 for k in range(K(p)+1, m))
        c1 += ok
        c2 += p == 11 or red(sum(bk(p, k) for k in range(K(p)+1)), p) == 0   # p=11: term n=m vanishes, b-form degenerate
        co = [red(Fr(nterm(p, j))/(-36)**j, p) if j else 0 for j in range(m+1)]
        P = flint.nmod_poly(co, p); roots = sorted((-int(g[0])) % p for g, e in P.factor()[1] if g.degree() == 1)
        c5 += 0 in roots and (-36) % p in roots; mx = max([mx] + [g.degree() for g, e in P.factor()[1]])
    print(f'(1) reindexed form (term ratios, truncation): {c1}/{n};  (2) truncated b-sum == 0 mod p: {c2}/{n};  (5) 0 and -36 are roots: {c5}/{n}, largest irreducible factor degree {mx}   (11<=p<{PMAX})')
    for mm in (11, 12):
        q = 4*mm+1; s = sum(Fr(comb(j-1, mm-j)*(4*j+mm)*(-36)**j, comb(mm+j, mm+1)) for j in range(1, mm+1) if mm-j <= j-1)
        print(f'(4) composite 4m+1={q}: B1 mod {q} =', s.numerator*pow(s.denominator, -1, q) % q if __import__("math").gcd(s.denominator, q) == 1 else 'denominator shares a factor')
    from mpmath import mp, mpf, rf as mrf, factorial, nsum, inf, sqrt
    mp.dps = 50
    s1 = nsum(lambda k: (16*k+5)*mrf(mpf(1)/2, k)*mrf(mpf(5)/8, k)*mrf(mpf(9)/8, k)/(factorial(k)*mrf(mpf(5)/4, k)**2*9**k), [0, inf])
    s3 = nsum(lambda k: (16*k+11)*mrf(mpf(1)/2, k)*mrf(mpf(11)/8, k)*mrf(mpf(15)/8, k)/(factorial(k)*mrf(mpf(7)/4, k)**2*9**k), [0, inf])
    print('(3) sum (16k+5)... =', mp.nstr(s1, 45), ' diff to 972^(1/4):', mp.nstr(s1-mpf(972)**0.25, 3))
    print('    sum (16k+11)... =', mp.nstr(s3, 45), ' diff to 81 sqrt2/(7 3^(1/4)):', mp.nstr(s3-81*sqrt(2)/(7*mpf(3)**0.25), 3))
    import l8_yhat_modp as Ym
    n = cY1 = cY2 = 0
    for p in primerange(11, PMAX):
        if p in (5, 7): continue
        h, SA, SigA, SigB, Y, g = pieces(p); P2 = p*p; n += 1
        q2 = ((pow(2, p-1, P2)-1)//p) % p; qt2 = ((pow(2, p-1, p**3)-1)//p) % P2
        cY1 += (red(Y, p) + q2*pow(2, -1, p)) % p == 0
        Ym.P = p; Yhat = Ym.g_direct(1, 6, Fr(1, 64)).b
        G = pow(gam(1, 4, p), 4, p); LA = (-pow(G, -1, p)) % p if p % 4 == 1 else G*pow(24, -1, p) % p
        sA = red(SA/p, p); dY = 0 if p % 4 == 1 else G*pow(32, -1, p) % p
        brk = (Yhat + q2*q2*pow(4, -1, p) - 2*red(SigA, p)*(sA-LA)) % p
        rhs = (-qt2*pow(2, -1, P2) + p*((3*pow(8, -1, p)*q2*q2 - dY - pow(2, -1, p)*brk) % p)) % P2
        cY2 += red(Y, P2) == rhs
    print(f'(Y) Y_p == -q2/2 mod p: {cY1}/{n};  Y_p identity mod p^2 with Yhat, Sigma_A, S_A/p: {cY2}/{n}   (11<=p<{PMAX})')
