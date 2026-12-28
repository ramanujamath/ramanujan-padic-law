"""hat Y mod p for L9 from the binomial form of the deformed companion, by pieces."""
import sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
sys.path.insert(0, __file__.rsplit('/', 2)[0] + '/d2_four')
from common import primes, md, fq, Lm3
from fractions import Fraction as Fr
from direct import yhat

def pieces(z, A, B, p):
    x = md(12*z, p); h = (p-1)//2
    inv = lambda a: pow(a % p, -1, p)
    fac = [1]
    for i in range(1, p): fac.append(fac[-1]*i % p)
    r = [0] + [(-1)**(i-1) * inv(3*fac[i-1]) % p for i in range(1, p)]
    # eps_j(0), eps_j'(0) split by class of i ( = class of j )
    eps = [0]*p; deps = [0]*p
    for j in range(1, p):
        e = d = 0
        prod = 1; hs = 0
        # i = j, j-3, ...
        for i in range(j, 0, -3):
            prod = prod * i**3 % p; hs = (hs + inv(i)) % p
            sgn = (-1)**((j-i)//3)
            t = sgn * r[i] * inv(prod)
            e += t; d += -3 * t * hs
        eps[j] = e % p; deps[j] = d % p
    f = [sum(eps[j]*inv(fac[k-j]) for j in range(1, k+1)) % p for k in range(p)]
    df = [sum(deps[j]*inv(fac[k-j]) for j in range(1, k+1)) % p for k in range(p)]
    ph = [1]
    for i in range(1, p): ph.append(ph[-1] * (2*i-1) * inv(2) % p)   # (1/2)_i
    T1 = sum((A+B*k)*pow(x, k, p)*ph[k]*f[k] for k in range(h+1)) * inv(2) % p
    P1 = sum(B*pow(x, k, p)*ph[k]*f[k] for k in range(h+1))
    P2 = 0; H = 0
    for k in range(h+1):
        P2 += (A+B*k)*pow(x, k, p)*ph[k]*f[k]*H
        if k < h: H = (H + 2*inv(2*k+1)) % p
    P3 = sum((A+B*k)*pow(x, k, p)*ph[k]*df[k] for k in range(h+1))
    tailc = 1
    for i in range(p):
        if i != h and i < p-1: pass
    # (1/2)_k' for k>h : prod_{i<k, i!=h} (1/2+i)
    P4 = 0
    for k in range(h+1, p):
        pr = 1
        for i in range(k):
            if i != h: pr = pr * (2*i+1) * inv(2) % p
        P4 += (A+B*k)*pow(x, k, p)*pr*f[k]
    i2 = inv(2)
    return T1, [P1*i2 % p, P2*i2 % p, P3*i2 % p, P4*i2 % p]

if __name__ == '__main__':
    for (z, A, B) in [(Fr(-1, 54), 2, 7), (Fr(-1, 243), 26, 133)]:
        for p in primes(11, 80):
            if p in (13, 19): continue
            T, Y = yhat(z, A, B, p)
            T1, P = pieces(z, A, B, p)
            print(z, p, T == T1, Y == sum(P) % p)
