"""Round 24 for (17,6,72) (E): lem:gengosper and prop:eQ in sec/digits.tex.
 (1) exact, N<=7: sum_{m=k}^{N-1} (2m+1+a)(1+a)_{m+k}/(m-k)! = (N+a/2)(1+a)_{N+k}/((k+1+a/2)(N-1-k)!), a symbolic;
     and the Pfaff-Saalschutz value T_j(x) = sum_i (-1)^i C(j,i)C(j+i,i)/(i+j+1+x) = (-1)^j (1+x)_j/(j+1+x)_{j+1}, j<=7.
 mod p, 11<=p<hi:
 (2) Q_p = sum_{k<=p-2} (-1)^k [ H_{k+1}(y'_k/(k+1) - f_k/(k+1)^2 - q f_k/(k+1)) - H2_{k+1} f_k/(k+1) ]  (q = q_p(8))
     satisfies Q_p == (b_KK - b_aa) - (b_KK - b_aK + b_aa), the identity behind prop:eQ;
 (3) Q_p == 3 q_p(2) a_1 + 9 q_p(2)^3 + (21/16) B  (equivalent to (e), not proved);
 (4) sum_{k<=p-2} (-1)^k f_k/(k+1)^3 == -(3/16) B - (9/2) q_p(2)^3  (not proved).
Usage: python3 e_first.py hi"""
import os, sys
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from conditions_fast import sums
from f72_DL_fast import primes, bmod
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 300
a, x = sp.symbols('a x')
rf = lambda z, n: sp.prod([z + i for i in range(n)]) if n > 0 else sp.Integer(1)
ok1 = all(sp.simplify(sum((2 * m + 1 + a) * rf(1 + a, m + k) / sp.factorial(m - k) for m in range(k, N))
                      - (N + a / 2) * rf(1 + a, N + k) / ((k + 1 + a / 2) * sp.factorial(N - 1 - k))) == 0
          for N in range(1, 8) for k in range(N))
ok1 &= all(sp.simplify(sum((-1)**i * sp.binomial(j, i) * sp.binomial(j + i, i) / (i + j + 1 + x) for i in range(j + 1))
                       - (-1)**j * rf(1 + x, j) / rf(j + 1 + x, j + 1)) == 0 for j in range(8))
print('(1) Gosper kernel identity (N<=7) and Pfaff-Saalschutz value of T_j (j<=7):', ok1)
bad = [0, 0, 0]; n = 0
for p in primes(11, hi):
    n += 1; s = sums(p); I = lambda z: pow(z % p, -1, p)
    q2 = (pow(2, p - 1, p * p) - 1) // p % p; q = 3 * q2 % p
    bKK, baK, baa, A1, B = [s[k_] % p for k_ in ('BKK', 'BaK', 'Baa', 'A1', 'B')]
    def mul(A, C): return [(A[0] * C[0]) % p, (A[0] * C[1] + A[1] * C[0]) % p, (A[0] * C[2] + A[1] * C[1] + A[2] * C[0]) % p]
    def inv(A):
        i0 = I(A[0]); r1 = (-A[1] * i0) * i0 % p; r2 = (-(A[1] * r1 + A[2] * i0)) * i0 % p; return [i0, r1, r2]
    y = [[1, 0, 0]]
    for k in range(1, p - 1):
        X = [k, 1, 0]; X1 = [k - 1, 1, 0]; t = mul([7 * k % p, 7, 0], X1); t[0] = (t[0] + 2) % p
        a_ = mul(t, y[k - 1]); b_ = mul(mul(X1, X1), y[k - 2] if k >= 2 else [0, 0, 0])
        y.append(mul([(a_[i] + 8 * b_[i]) % p for i in range(3)], inv(mul(X, X))))
    Q = 0; H = 0; H2 = 0; W3 = 0
    for k in range(p - 1):
        H += I(k + 1); H2 += I((k + 1)**2)
        f0, f1 = y[k][0], y[k][1]
        Q += (-1)**k * (H * (f1 * I(k + 1) - f0 * I((k + 1)**2) - q * f0 * I(k + 1)) - H2 * f0 * I(k + 1))
        W3 += (-1)**k * f0 * I((k + 1)**3)
    Q %= p
    bad[0] += (Q - (bKK - baa) + (bKK - baK + baa)) % p != 0
    bad[1] += (Q - 3 * q2 * A1 - 9 * q2**3 - 21 * B * I(16)) % p != 0
    bad[2] += (W3 + 3 * B * I(16) + 9 * q2**3 * I(2)) % p != 0
print('at %d primes 11<=p<%d, failures of (2), (3), (4):' % (n, hi), bad)
