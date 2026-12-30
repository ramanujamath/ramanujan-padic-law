"""Split D(s~) for L9 at -1/54, -1/243 by the reciprocal-binomial weight:
lower M<n=(p-1)/2 (weight == 0 mod p), middle M=n (weight 1/binom(p-1,n)), upper n<M<p
(weight == binom(2m,m)(1-2p(H_{2m}-H_m)) mod p^2, m=p-1-M)."""
import sys
sys.path.insert(0, __file__.rsplit('/', 2)[0]); sys.path.insert(0, __file__.rsplit('/', 3)[0] + '/d2_four')
from common import primes, md, fq, Lm3, Li2
from fractions import Fraction as Fr
from math import comb, factorial
from dual import zag_mod

SER = [(Fr(-1, 54), 2, 7, 2), (Fr(-1, 243), 26, 133, 9)]
abc = (9, 3, 27)

def weight(M, p, Mod):
    num, den = p*factorial(M)**2, factorial(2*M+1)
    while num % p == 0 and den % p == 0: num //= p; den //= p
    return num * pow(den, -1, Mod) % Mod

def split(z, A, B, p, K=3):
    Mod = p**K
    u, t = zag_mod(abc, p, Mod)
    x = md(1/(27*z), Mod)
    n = (p-1)//2
    lo = mid = up = 0
    for M in range(p):
        term = (B*M+B-A) * pow(x, M, Mod) * weight(M, p, Mod) * t[M] % Mod
        if M < n: lo += term
        elif M == n: mid += term
        else: up += term
    return lo % Mod, mid % Mod, up % Mod, u, t

def check_reflect(p, Mod):
    """weight(p-1-m) == binom(2m,m)(1-2p(H_2m - H_m)) mod p^2 for m<n."""
    n = (p-1)//2
    for m in range(n):
        H = lambda k: sum(pow(i, -1, Mod) for i in range(1, k+1))
        rhs = comb(2*m, m) * (1 - 2*p*(H(2*m) - H(m))) % Mod
        if (weight(p-1-m, p, Mod) - rhs) % Mod: return False
    return True

if __name__ == '__main__':
    print('reflection of weights mod p^2:', all(check_reflect(p, p*p) for p in primes(11, 120)))
    for (z, A, B, W) in SER:
        rows = []
        for p in primes(11, 80):
            if p in (13, 19): continue
            lo, mid, up, u, t = split(z, A, B, p)
            assert lo % p == 0
            rows.append((p, (lo//p) % p, mid % p, up % p))
        print(z, rows[:6])
