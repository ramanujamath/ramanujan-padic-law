"""Round 23 for (17,6,72) (E): lem:Phirefl and prop:estruct in sec/digits.tex. Mod p, 11<=p<hi:
 (1) a_1 == (5/4) H2_{floor(p/3)}, so (e) <=> 7b_KK + b_aK - 9b_aa == 24 q_p(2) a_1 + (81/2) q_p(2)^3 + (49/4) B,
     and, given (d), <=> b_KK - b_aa == 3 q_p(2) a_1 + (9/2) q_p(2)^3 + (25/16) B;
 (2) reflection: Phi(X,Y) - 1 == X sum_{k<=p-2} (-1)^k (1-Y)_k/(1+X)_{k+1} (alpha_p(Y) y_k(-Y) + beta_p(Y) S_k(-Y)),
     coefficients of X, X^2, XY, X^3, X^2Y, XY^2 (= a_0, a_2, a_1, b_aa, b_aK, b_KK), with alpha_p == e^{qY}, beta_p == -7Y^2 mod Y^3.
Usage: python3 e_reflect.py hi"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from conditions_fast import sums
from f72_DL_fast import primes, bmod
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 300
D = 3  # total degree kept in (X,Y)
def run(p):
    I = lambda z: pow(z % p, -1, p)
    # bivariate series: dict (i,j)->coef, i+j<=D
    def m2(A, B):
        C = {}
        for (a, b), u in A.items():
            for (c, d), v in B.items():
                if a + b + c + d <= D: C[(a + c, b + d)] = (C.get((a + c, b + d), 0) + u * v) % p
        return C
    def inv1(c0, cx, cy):  # 1/(c0 + cx X + cy Y)
        i0 = I(c0); R = {}
        for a in range(D + 1):
            for b in range(D + 1 - a):
                from math import comb
                R[(a, b)] = comb(a + b, a) * pow(-cx * i0 % p, a, p) * pow(-cy * i0 % p, b, p) * i0 % p
        return R
    q = (pow(8, p - 1, p * p) - 1) // p % p
    # y_k(w), S_k(w) unsigned deformed Franel in w, mod w^4, then substitute w=-Y
    def mul(A, B): return [sum(A[i] * B[n - i] for i in range(n + 1)) % p for n in range(4)]
    def inv(A):
        r = [I(A[0])]
        for n in range(1, 4): r.append(-sum(A[i] * r[n - i] for i in range(1, n + 1)) * r[0] % p)
        return r
    y = [[1, 0, 0, 0]]; S = [[0, 0, 0, 0]]; ym = [0] * 4   # S_0 = 0, S_1 = 1
    for k in range(1, p - 1):
        x = [k, 1, 0, 0]; x1 = [k - 1, 1, 0, 0]; t = mul([7 * k % p, 7, 0, 0], x1); t[0] = (t[0] + 2) % p
        ix = inv(mul(x, x)); xx = mul(x1, x1)
        def st(a, b): return mul([(u + 8 * v) % p for u, v in zip(mul(t, a), mul(xx, b))], ix)
        yn = st(y[k - 1], y[k - 2] if k >= 2 else ym); Sn = st(S[k - 1], S[k - 2]) if k >= 2 else [1, 0, 0, 0]
        y.append(yn); S.append(Sn)
    toY = lambda A: {(0, j): A[j] * (-1)**j % p for j in range(4) if j <= D}
    alpha = {(0, 0): 1, (0, 1): q, (0, 2): q * q * I(2) % p}; beta = {(0, 2): p - 7}
    tot = {}; num = {(0, 0): 1}; den = inv1(1, 1, 0)  # (1-Y)_0 / (1+X)_1
    for k in range(p - 1):
        if k > 0:
            num = m2(num, {(0, 0): k, (0, 1): p - 1})     # (k - Y)
            den = m2(den, inv1(k + 1, 1, 0))             # 1/(k+1+X)
        term = m2(m2(num, den), {kk: (v + w_) % p for kk in set(m2(alpha, toY(y[k]))) | set(m2(beta, toY(S[k])))
                                  for v, w_ in [(m2(alpha, toY(y[k])).get(kk, 0), m2(beta, toY(S[k])).get(kk, 0))]})
        for kk, v in term.items(): tot[kk] = (tot.get(kk, 0) + (-1)**k * v) % p
    c = lambda a, b: tot.get((a - 1, b), 0)   # coefficient of X^a Y^b in Phi-1 = X * tot
    return dict(a0=c(1, 0), a2=c(2, 0), a1=c(1, 1), baa=c(3, 0), baK=c(2, 1), bKK=c(1, 2))
bad1 = [0, 0, 0]; bad2 = 0; n = 0
for p in primes(11, hi):
    n += 1; s = sums(p); I = lambda z: pow(z % p, -1, p)
    bKK, baK, baa, A0, A1, A2, B = [s[k] % p for k in ('BKK', 'BaK', 'Baa', 'A0', 'A1', 'A2', 'B')]
    q2 = (pow(2, p - 1, p * p) - 1) // p % p
    H2 = sum(pow(k * k, -1, p) for k in range(1, p // 3 + 1)) % p
    bad1[0] += (A1 - 5 * H2 * I(4)) % p != 0
    bad1[1] += (7 * bKK + baK - 9 * baa - 24 * q2 * A1 - 81 * q2**3 * I(2) - 49 * B * I(4)) % p != 0
    bad1[2] += (bKK - baa - 3 * q2 * A1 - 9 * q2**3 * I(2) - 25 * B * I(16)) % p != 0
    r = run(p)
    bad2 += [r['a0'], r['a2'], r['a1'], r['baa'], r['baK'], r['bKK']] != [A0 % p, A2, A1, baa, baK, bKK]
print('(1) at %d primes 11<=p<%d, failures of a_1 == (5/4)H2, the structural (e), and its form given (d):' % (n, hi), bad1)
print('(2) failures of the reflection formula for the six coefficients:', bad2)
