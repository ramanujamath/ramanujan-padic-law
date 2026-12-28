"""hat Y == (T_1 - g(-p))/p with g(-p) as the dual sum (reflection at w=-p)."""
import sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
sys.path.insert(0, __file__.rsplit('/', 2)[0] + '/d2_four')
from common import primes, md, fq, Lm3, Li2
from fractions import Fraction as Fr
from math import comb
from direct import yhat

def zag_mod(abc, N, M):
    a, b, c = abc
    u = [1, b % M]; t = [0, pow(2, -1, M)]
    for n in range(2, N):
        d = pow(n*n, -1, M)
        for y in (u, t):
            y.append(((a*n*n - a*n + b)*y[n-1] - c*(n-1)**2*y[n-2]) * d % M)
    return u, t

def duals(abc, z, A, B, p, K=4):
    a, b, c = abc
    M = p**K
    u, t = zag_mod(abc, p, M)
    icz = md(1/(c*z), M)
    Du = Ds = 0
    for m in range(p):
        cb = (2*m+1)*comb(2*m, m)
        # p/cb as p-adic number mod p^(K-1)
        e = 0; cc = cb
        while cc % p == 0: cc //= p; e += 1
        wgt = pow(p, 1-e, M) * pow(cc, -1, M) % M if e <= 1 else None
        fac = (B*m + B - A) * pow(icz, m, M) * wgt % M
        Du += fac*u[m]; Ds += fac*t[m]
    T1 = sum((A+B*k)*comb(2*k, k)*t[k]*pow(md(z, M), k, M) for k in range(p)) % M
    return Du % M, Ds % M, T1, u, t

if __name__ == '__main__':
    abc = (9, 3, 27)
    for (z, A, B) in [(Fr(-1, 54), 2, 7), (Fr(-1, 243), 26, 133)]:
        res = []
        for p in primes(11, 120):
            if (A*B*z.numerator*z.denominator) % p == 0: continue
            M = p**4
            Du, Ds, T1, u, t = duals(abc, z, A, B, p)
            g = -comb(2*p, p) * pow(2, -1, M) * pow(md(z, M), p-1, M) * (t[p-1]*Du - u[p-1]*Ds) % M
            d = (T1 - g) % (p*p)
            assert d % p == 0
            Y = yhat(z, A, B, p)[1]
            res.append((d//p) % p == Y)
        print(z, all(res), len(res))
