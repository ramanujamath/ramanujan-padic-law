"""hat Y for L9 at -1/54, -1/243 directly from Lemma d2exact (dual numbers mod p)."""
import sys
sys.path.insert(0, __file__.rsplit('/', 2)[0] + '/d2_four')
from common import primes, md, fq, Lm3
from fractions import Fraction as Fr

a, b, c = 9, 3, 27

def dmul(x, y, p): return ((x[0]*y[0]) % p, (x[0]*y[1] + x[1]*y[0]) % p)
def dinv(x, p):
    i = pow(x[0], -1, p); return (i, (-x[1]*i*i) % p)

def yhat(z, A, B, p):
    """g(w) mod (p, w^2): returns (T1 mod p, hatY mod p)."""
    zz = md(z, p)
    rho = [(0, 0), (1, 0)]
    for k in range(2, p):
        # n = k + w
        P = lambda n0, n1: None
        n = (k, 1)
        # 2(2n-1)(a n(n-1)+b)
        t1 = ((2*(2*k-1)) % p, 4)
        nn1 = (k*(k-1) % p, (2*k-1) % p)
        t2 = ((a*nn1[0]+b) % p, a*nn1[1] % p)
        Pn = dmul(t1, t2, p)
        # 4c(n-1)(2n-1)(2n-3)
        Qn = dmul(dmul(((4*c*(k-1)) % p, 4*c % p), ((2*k-1) % p, 2), p), ((2*k-3) % p, 2), p)
        n3 = dmul(dmul(n, n, p), n, p)
        num = ((Pn[0]*rho[-1][0] - Qn[0]*rho[-2][0]) % p,
               (Pn[0]*rho[-1][1] + Pn[1]*rho[-1][0] - Qn[0]*rho[-2][1] - Qn[1]*rho[-2][0]) % p)
        rho.append(dmul(num, dinv(n3, p), p))
    # factor (1+2w)/(1+w)^3 = 1 - w + ...
    g0 = g1 = 0
    zk = 1
    for k in range(p):
        r0, r1 = rho[k]
        s0, s1 = r0, (r1 - r0) % p
        g0 += (A + B*k) * s0 * zk
        g1 += B * s0 * zk + (A + B*k) * s1 * zk
        zk = zk * zz % p
    return g0 % p, g1 % p

if __name__ == '__main__':
    PM = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    for (z, A, B, law) in [(Fr(-1, 54), 2, 7, (Fr(-1, 4), {2: 1}, Fr(25, 8))),
                           (Fr(-1, 243), 26, 133, (Fr(-9, 2), {3: 1}, Fr(185, 4)))]:
        ok = n = 0
        for p in primes(11, PM):
            if p in (13, 19, 7): continue
            T, Y = yhat(z, A, B, p)
            L, chi = Lm3(p)
            q = sum(fq(l, p, p) for l in law[1]) % p
            pred = (md(law[0], p)*q*q + md(law[2], p)*chi*L) % p
            n += 1; ok += (pred == Y)
        print(z, ok, '/', n)
