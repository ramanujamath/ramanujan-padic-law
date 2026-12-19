"""(E)-thread, round 7 (2026-12-19). Checks for Lemma lem:legharm2 and Proposition prop:L56:
 (1) the exact identities (i)-(v) of lem:legharm2 and the tail formula sum_{r>=j} t(n,r)/(n+r) = -(n+j-1) t(n-1,j-1)/n^2, n <= N0;
 (2) the identity of prop:L56 for sum_r t(N,r)/r (Z_r - Y_r^2) in terms of S_N, sum t O/r, H_N, H2_N, H3_N, all n <= N0;
 (3) modulo p, 11 <= p < P: sum_{k<p} H_{k-1}/k^2 = B, S_N = 3B/2, H3_N = -2B, sum_{r<=N} t O_r/r = -7B/2, and (L56) itself.
Usage: python3 scripts/conjB_leg32_L56.py [P]"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from math import comb
from sympy import primerange
from conjB_E_deformed_lucas import Bp3, vp
def t(n, r): return (-1)**r*comb(n, r)*comb(n+r, r)
def harm(m):
    H = [[Fr(0)] for _ in range(4)]
    for i in range(1, m+1):
        for k in (1, 2, 3): H[k].append(H[k][-1]+Fr(1, i**k))
    return H
def checks_exact(N0=14):
    H = harm(2*N0+2); ok = True
    O = [sum((Fr(1, (2*i+1)**2) for i in range(r)), Fr(0)) for r in range(N0+1)]
    S = [sum((H[1][k-1]/k**2 for k in range(1, n+1)), Fr(0)) for n in range(N0+1)]
    for n in range(1, N0+1):
        R = range(1, n+1); D = lambda r: H[1][2*r]-H[1][r]; E = lambda r: H[2][2*r]-H[2][r]
        ok &= sum(Fr(t(n, r), r**3) for r in R) == -Fr(4, 3)*H[1][n]**3-Fr(2, 3)*H[3][n]
        ok &= sum(Fr(t(n, r), r)*H[2][r] for r in R) == -2*H[3][n]
        ok &= sum(Fr(t(n, r), r*r)*D(r) for r in R) == -2*H[1][n]*H[2][n]+H[3][n]+2*S[n]
        ok &= sum(Fr(t(n, r), r)*(D(r)**2-E(r)) for r in R) == 2*S[n]
        ok &= sum(Fr(t(n, s), 2*s+1)*H[2][s] for s in range(n+1)) == -2*H[2][n]/(2*n+1)
        ok &= all(sum(Fr(t(n, r), n+r) for r in range(j, n+1)) == -Fr(n+j-1, n*n)*t(n-1, j-1) for j in range(1, n+2))
        Z = lambda r: 8*H[2][2*r]-4*H[2][r]-Fr(1, r*r); Y = lambda r: 4*D(r)-Fr(1, r)
        lhs = sum(Fr(t(n, r), r)*(Z(r)-Y(r)**2) for r in R)
        rhs = -16*S[n]-8*sum(Fr(t(n, r), r)*O[r] for r in R)+Fr(8, 3)*H[1][n]**3-16*H[1][n]*H[2][n]-Fr(32, 3)*H[3][n]
        ok &= lhs == rhs
    return ok
def checks_p(p):
    N = (p-1)//2; B = Fr(Bp3(p)); q = Fr(pow(2, p-1)-1, p); H = harm(p-1)
    S = lambda n: sum((H[1][k-1]/k**2 for k in range(1, n+1)), Fr(0))
    O = lambda r: sum((Fr(1, (2*i+1)**2) for i in range(r)), Fr(0))
    a = {r: Fr(comb(2*r, r)**2, r*16**r) for r in range(1, N+1)}
    Y = {r: 4*(H[1][2*r]-H[1][r])-Fr(1, r) for r in a}; Z = {r: 8*H[2][2*r]-4*H[2][r]-Fr(1, r*r) for r in a}
    vals = [S(p-1)-B, S(N)-Fr(3, 2)*B, H[3][N]+2*B, sum(Fr(t(N, r), r)*O(r) for r in a)+Fr(7, 2)*B,
            sum(a[r]*(Z[r]-Y[r]**2) for r in a)+Fr(64, 3)*q**3-Fr(76, 3)*B]
    return all(vp(x, p) >= 1 for x in vals)
if __name__ == '__main__':
    P = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    print('(1),(2) exact identities, n <= 14:', checks_exact())
    ps = list(primerange(11, P)); bad = [p for p in ps if not checks_p(p)]
    print(f'(3) congruences mod p at all {len(ps)} primes 11 <= p < {P}; failures: {bad}')
