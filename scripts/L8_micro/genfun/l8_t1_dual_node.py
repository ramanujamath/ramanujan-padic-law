"""L8 at 1/64, first digit of T_1 through the generating function (remark after rem:L8micro64).

Notation: h=(p-1)/2, u=1/12, phi_n = phi_n(0) of Lemma lem:L8compbinom (n^2 phi_n = 16(n-1)^2 phi_{n-2} + (-4)^{n-1}),
  T  = sum_{n<=h} C(h,n) (-u)^n (4n+1) phi_n,   so that T_1 == (3/p) T  (Prop. prop:L8T1charsum).
Dual polynomial: c_m = (4m+1) C(h,m) (-u)^m (0<=m<=h), b_{h+1}=b_{h+2}=0,
  m^2 b_m - 16 (m+1)^2 b_{m+2} = c_m   (1<=m<=h),   B(y) = sum_{m=1}^h b_m y^m.
Checks, at every prime 11 <= p < PMAX (mod p):
 (a) T == sum_m (-4)^{m-1} b_m = -(1/4) B(-4), and T == -(1/2)(3/p) q_p(2);
 (b) (y^2 theta^2 - 16 (theta-1)^2) B = y^2 (1+4 theta)(1-u y)^h - (1+16 b_2) y^2   (coefficientwise);
 (c) the node relation 2 (theta B)(-4) - B(-4) == Rhat(-4), Rhat = (1+4theta)(1-uy)^h - 1 - 16 b_2;
 (d) b_1 == 0, i.e. sum_{2s+1<=h} C(h,2s+1)(-u)^{2s+1}(8s+5) 16^s/((2s+1)^2 C(h,s)^2) == 0;
 (e) sum_{n=0}^h C(h,n)(-u)^n (4n+1) [x^n] G_0 == 0, G_0 = sum_s C(2s,s)^2 x^{2s};
 (f) B has no further structure we could see: we print its factorisation for p < 60.
Archimedean twins (mpmath, 40 digits): with (1/2)_n/n! in place of (-1)^n C(h,n),
  sum_n (1/2)_n/n! 12^{-n} (4n+1) phi_n = sqrt3 G/pi - (sqrt3/4) log 2   (G Catalan),
  the b_1 sum = sqrt3 pi/24,  the G_0 sum = 2 sqrt3/pi  (Ramanujan's (8k+1)/9^k series).
"""
import sys
from math import comb
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 300


def primes(a, b):
    return [n for n in range(a, b) if n > 1 and all(n % d for d in range(2, int(n**.5)+1))]


def leg(a, P):
    a %= P
    return 0 if a == 0 else (1 if pow(a, (P-1)//2, P) == 1 else -1)


def check(p):
    h = (p-1)//2
    inv = lambda x: pow(x % p, -1, p)
    u = inv(12)
    phi = {-1: 0, 0: 0}
    for n in range(1, p-1):
        phi[n] = (16*(n-1)**2*phi[n-2] + pow(-4, n-1, p))*inv(n*n) % p
    c = {m: (4*m+1)*comb(h, m)*pow(-u, m, p) % p for m in range(0, h+1)}
    T = sum(c[n]*phi[n] for n in range(1, h+1)) % p
    b = {h+1: 0, h+2: 0}
    for m in range(h, 0, -1):
        b[m] = (c[m] + 16*(m+1)**2*b[m+2])*inv(m*m) % p
    Bm4 = sum(b[m]*pow(-4, m, p) for m in range(1, h+1)) % p
    q2 = ((pow(2, p-1, p*p)-1)//p) % p
    ok_a = (T + inv(4)*Bm4) % p == 0 and (T + leg(3, p)*q2*inv(2)) % p == 0
    # (b): coefficient of y^k, k = 1..h+2
    bb = lambda m: b.get(m, 0) if m >= 1 else 0
    ok_b = True
    for k in range(1, h+3):
        lhs = ((k-2)**2*bb(k-2) - 16*(k-1)**2*bb(k)) % p
        rhs = (c.get(k-2, 0) if k >= 2 else 0) - (1+16*b[2] if k == 2 else 0)
        if k == 2:
            rhs = (c[0] - 1 - 16*b[2])
        ok_b &= (lhs - rhs) % p == 0
    # (c)
    thBm4 = sum(m*b[m]*pow(-4, m, p) for m in range(1, h+1)) % p
    Rhat = (sum(c[m]*pow(-4, m, p) for m in range(0, h+1)) - 1 - 16*b[2]) % p
    ok_c = (2*thBm4 - Bm4 - Rhat) % p == 0
    ok_d = b[1] % p == 0
    G0 = lambda n: (comb(n, n//2)**2 if n % 2 == 0 else 0)
    ok_e = sum(c[n]*G0(n) for n in range(0, h+1)) % p == 0
    return ok_a, ok_b, ok_c, ok_d, ok_e, b


def archimedean():
    from mpmath import mp, mpf, rf, factorial, binomial, pi, sqrt, log, catalan
    mp.dps = 40
    N = 400
    phi = {-1: mpf(0), 0: mpf(0)}
    for n in range(1, N):
        phi[n] = (16*(n-1)**2*phi[n-2] + (-4)**(n-1))/mpf(n*n)
    S = sum(rf(mpf(1)/2, n)/factorial(n)*mpf(12)**(-n)*(4*n+1)*phi[n] for n in range(1, N))
    S1 = sum(rf(mpf(1)/2, 2*s+1)/factorial(2*s+1)*mpf(12)**(-(2*s+1))*(8*s+5)*mpf(256)**s
             / ((2*s+1)**2*binomial(2*s, s)**2) for s in range(300))
    S0 = sum(rf(mpf(1)/2, 2*s)/factorial(2*s)*mpf(144)**(-s)*(8*s+1)*binomial(2*s, s)**2 for s in range(300))
    print("archimedean: S - (sqrt3 G/pi - sqrt3/4 log2) =", S - (sqrt(3)*catalan/pi - sqrt(3)/4*log(2)))
    print("archimedean: b1 sum - sqrt3 pi/24 =", S1 - sqrt(3)*pi/24)
    print("archimedean: G0 sum - 2 sqrt3/pi =", S0 - 2*sqrt(3)/pi)


if __name__ == '__main__':
    bad = []
    PS = primes(11, PMAX)
    for p in PS:
        r = check(p)
        if not all(r[:5]):
            bad.append((p, r[:5]))
    print("primes 11<=p<%d: %d; failures of (a)-(e):" % (PMAX, len(PS)), bad)
    try:
        import flint
        for p in primes(11, 60):
            b = check(p)[5]
            h = (p-1)//2
            B = flint.nmod_poly([0]+[b[m] for m in range(1, h+1)], p)
            print("p=%d  B factors:" % p, B.factor())
    except ImportError:
        pass
    archimedean()
