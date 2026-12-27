# Leg32 at 1/576: the L-value of A'' sits in one single sum.
#   K = sum_{k=1}^h C(h,k)^2 H_k/k == sum C(2k,k)^2 H_k/(k 16^k)  (mod p),
#   (a) K == 8 chi_{-4}(p) L(3-p, chi_{-4})            (mod p)
#   (b) A'' - K == 2q2^2 + 2q3^2 - 2Li2(-2) + 2Li2(1/3) - Li2(1/9)  (mod p)
import sys
sys.path.insert(0, '.')
from leg576_tau_fit import C, primerange, Lchi
from leg576_A2_single import A2
from sympy import kronecker_symbol as kr
def Li2(x, p): return sum(pow(x, k, p)*pow(k, -2, p) for k in range(1, p)) % p
lo, hi = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (7, 300)
bad = []; n = 0
for p in primerange(max(lo, 7), hi):
    h = (p-1)//2; inv = lambda a: pow(a % p, -1, p)
    Hn = [0]
    for t in range(1, p): Hn.append((Hn[-1]+inv(t)) % p)
    K = sum(int(C(h, k) % p)**2*Hn[k]*inv(k) for k in range(1, h+1)) % p
    L = kr(-4, p)*Lchi(p, -4) % p
    q2 = ((pow(2, p-1, p*p)-1)//p) % p; q3 = ((pow(3, p-1, p*p)-1)//p) % p; i3 = inv(3)
    n += 1
    if (K-8*L) % p: bad.append(('K', p))
    if (A2(p)-K-(2*q2*q2+2*q3*q3-2*Li2(p-2, p)+2*Li2(i3, p)-Li2(inv(9), p))) % p: bad.append(('rest', p))
print(n, 'primes', lo, '<= p <', hi, ' failures:', bad)
