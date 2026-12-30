# (G64) brief D round 2: X_p/p mod p as a truncated mirror-type sum at 9 (p == 1 mod 4).
# p == 5 mod 8 (m odd):  sum_{i<=(m-1)/2} (16i+5) 9^i (3/8)_i^2 (5/8)_i/(i!(1/2)_i(9/8)_i)  == 0 mod p
# p == 1 mod 8 (m even): sum_{i<=m/2-1} (16i+13) 9^i (7/8)_i^2 (9/8)_i/(i!(3/2)_i(13/8)_i) == 0 mod p
# and termwise proportional to the binomial terms of prop:L8SAred(3) at n = ceil((m+1)/2) + i.
import sys
from fractions import Fraction as Fr
from math import comb
from sympy import primerange
sys.path.insert(0, __file__.rsplit('/', 1)[0] + '/..')
from g64_proof import poch, red
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
ok0 = okt = n = 0
for p in primerange(13, PMAX):
    if p % 4 != 1: continue
    m = (p-1)//4; n += 1
    if m % 2: a, b, c, d, e, L, n0 = Fr(3,8), Fr(5,8), Fr(1,2), Fr(9,8), 5, (m-1)//2, (m+1)//2
    else:     a, b, c, d, e, L, n0 = Fr(7,8), Fr(9,8), Fr(3,2), Fr(13,8), 13, m//2-1, m//2+1
    u = [red((16*i+e)*Fr(9)**i*poch(a, i)**2*poch(b, i)/(poch(Fr(1), i)*poch(c, i)*poch(d, i)), p) for i in range(L+1)]
    t = [comb(n0+i-1, m-n0-i)*(4*(n0+i)+m)*pow(-36, n0+i, p)*pow(comb(m+n0+i, m+1), -1, p) % p for i in range(L+1)]
    ok0 += sum(u) % p == 0
    rat = {t[i]*pow(u[i], -1, p) % p for i in range(L+1) if u[i]}
    okt += len(rat) <= 1 and all((u[i] == 0) == (t[i] == 0) for i in range(L+1))
print(f'primes 13<=p<{PMAX}, p==1 mod 4: {n};  U-sum == 0 mod p: {ok0}/{n};  termwise proportional to the binomial form: {okt}/{n}')
