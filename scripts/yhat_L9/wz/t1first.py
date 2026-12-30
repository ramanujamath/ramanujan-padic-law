"""First digit of the T_1 law for L9 at -1/54 as a level-one sum: T_1 == (11/p)(3/22) sum_{j<=h}(5+21j)C(h,j)(2/33)^j kappa_j (mod p)."""
import sys
from core import *
from lll import md_
def T1(abc, z, A, B, p, Mod):
    u, t = zag(abc, p, Mod)
    zz = md(z, Mod)
    return sum((A+B*k)*comb(2*k, k)*t[k]*pow(zz, k, Mod) for k in range(p)) % Mod
def leg(a, p): return pow(a % p, (p-1)//2, p) if pow(a % p, (p-1)//2, p) == 1 else -1
if __name__ == '__main__':
    z, A, B = Fr(-1, 54), 2, 7
    ok = ok2 = n = 0
    for p in primes(13, 400):
        if p in (7, 11): continue
        h = (p-1)//2
        T = T1(L9, z, A, B, p, p)
        k = kappa(p, p)
        S = sum((5+21*j)*comb(h, j)*pow(md(Fr(2, 33), p), j, p)*k[j] for j in range(h+1)) % p
        pred = leg(11, p)*md(Fr(3, 22), p)*S % p
        n += 1; ok += (pred == T); ok2 += (T == md(Fr(-1, 2), p)*fq(2, p, p) % p)
    print('transport', ok, '/', n, '  T1 == -q2/2:', ok2, '/', n)

def W_exact_test(hmax=15):
    """W(h) = sum_{k<=h}(2+7k)C(h,k)(2/27)^k s~_k (exact) minus H_h/4: divisible by 2h+1 when 2h+1 is prime only."""
    from fractions import Fraction as Fr
    s = [Fr(0), Fr(1, 2)]
    for n in range(2, hmax+2):
        s.append(((9*n*n - 9*n + 3)*s[n-1] - 27*(n-1)**2*s[n-2])/(n*n))
    out = []
    for h in range(2, hmax+1):
        W = sum((2+7*k)*comb(h, k)*Fr(2, 27)**k*s[k] for k in range(h+1))
        d = W - sum(Fr(1, i) for i in range(1, h+1))/4
        out.append((2*h+1, d.numerator % (2*h+1) == 0))
    return out
if __name__ == '__main__':
    print('W(h) - H_h/4 == 0 mod 2h+1 for 2 <= h <= 15:', W_exact_test())
