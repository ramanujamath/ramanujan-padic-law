"""Round 4 of the four-large-series thread: prop:legtransport to second order (Leg54, Leg32).
Exact: T1 = sum_{n<p}(A+Bn) s_n z^n = sum_{k<p} (-1)^k Y_k E_p(k), E_p(k) = sum_{n=k}^{p-1}(A+Bn) lam^{n-k} C(n-1/2,n-k) z^n.
Claim, for k <= h = (p-1)/2, mod p^2 (y = lam z, N = h - k, U = (1-y)^h, H(y) = sum_{i=1}^{p-1} y^i/i):
  (-1)^k E_p(k) == U w0^k [ alpha + beta k - (p/2) B y/(1-y) ] + (p/2) (-1)^k sum_m r_{k,m} (A+B(k+m)) lam^m z^{k+m},
  where r_{k,m} = coefficient of y^m (m <= p-1-k) in (1-y)^N H(y).
Also checks: Y_k == 0 mod p for h < k < p; T1 mod p^2 assembled from the claim equals the direct T1; and
  S_p == A chi p + p^2 4c eps_p z (...)  is not re-checked here (prop:legtransport(3)).
Usage: python3 scripts/leg_transport_p2.py PMIN PMAX"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
from fit_p2 import SERIES
FAM = {'Leg (54,21,729)': (54, 21, 729, 108, lambda k: Fr(6 * (2*k-1) * (3*k-1) * (3*k-2), k**3)),
       'Leg (32,12,256)': (32, 12, 256, 64, lambda k: Fr(8 * (2*k-1)**3, k**3))}
def md(x, M): x = Fr(x); return x.numerator * pow(x.denominator, -1, M) % M
def check(i, p):
    fam, z, A, B, D = SERIES[i]; a, b, c, lam, rat = FAM[fam]
    M = p * p; h = (p - 1) // 2
    # second solution s_n mod p^2 of the C-family recurrence (s_0 = 0, s_1 = 1), as in obs:closed
    s = [0, 1]
    for n in range(2, p):
        al = 2*(2*n-1)*(a*(n-1)**2 + a*(n-1) + b); be = 4*c*(n-1)*(2*n-3)*(2*n-1)
        s.append((al*s[n-1] - be*s[n-2]) * pow(n**3, -1, M) % M)
    zz = md(z, M)
    T1 = sum((A + B*n) * s[n] * pow(zz, n, M) for n in range(p)) % M
    # Y_k = sum_{j<=k} f_j (g_k/g_j) j^-3, f_j = -lam^{j-1} (3/2)_{j-1}/(j-1)!
    f = [0] * p; P32 = Fr(1)
    for j in range(1, p):
        f[j] = md(-Fr(lam)**(j-1) * P32, M); P32 *= Fr(2*j+1, 2*j)
    Y = [0] * p
    for k in range(1, p):
        acc = 0; r = 1
        for j in range(k, 0, -1):
            acc = (acc + f[j] * r * pow(j**3, -1, M)) % M; r = r * md(rat(j), M) % M
        Y[k] = acc
    assert all(Y[k] % p == 0 for k in range(h+1, p)), 'Y_k not 0 mod p'
    # E_p(k) directly
    def E(k):
        tot = 0; C = Fr(1)
        for n in range(k, p):
            tot += (A + B*n) * Fr(lam)**(n-k) * C * z**n
            C *= Fr(2*n+1, 2) / (n - k + 1)
        return md(tot, M)
    y = lam * z; w0 = -z / (1 - y); alpha = A - Fr(lam, 2) * B * w0; beta = B * (1 - lam * w0)
    U = pow(md(1 - y, M), h, M)
    Hc = [Fr(0)] + [Fr(1, i) for i in range(1, p)]
    ok = True; T1c = 0
    for k in range(0, p):
        Ek = E(k)
        if k <= h:
            N = h - k
            P = [sp.binomial(N, t) * (-1)**t for t in range(N+1)]
            r = [sum(P[t] * Hc[m-t] for t in range(0, min(N, m)+1) if m - t >= 1) for m in range(p - k)]
            corr = sum(r[m] * (A + B*(k+m)) * Fr(lam)**m * z**(k+m) for m in range(p - k))
            pred = (U * md(w0**k * (alpha + beta*k - Fr(p, 2) * B * y / (1 - y)), M) + md(Fr(p, 2) * (-1)**k * corr, M)) % M
            if (pow(-1, k) * Ek - pred) % M: ok = False
        T1c = (T1c + (-1)**k * Y[k] * Ek) % M
    return ok, T1c == T1
if __name__ == '__main__':
    pmin, pmax = int(sys.argv[1]), int(sys.argv[2])
    for i in range(53, 65):
        fam, z, A, B, D = SERIES[i]; lam = FAM[fam][3]
        okE = okT = n = 0
        for p in sp.primerange(pmin, pmax):
            if any(t % p == 0 for t in (z.numerator, z.denominator, (1 - lam*z).numerator, (1 - lam*z).denominator, A, B)): continue
            e, t = check(i, p); okE += e; okT += t; n += 1
        print(i, fam, z, 'E_p(k) claim', f'{okE}/{n}', 'T1 assembly', f'{okT}/{n}', flush=True)
