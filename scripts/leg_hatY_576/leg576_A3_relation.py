# Leg32 at 1/576.  A''' = sum_{j<M<=h} c_M w_{M,j} H_{2M-1-j} (mod p), the companion of A'' = sum c_M w_{M,j} H_j.
# Checks (1) A''' == sum_M e_M Y_M with Y_M = sum_{k<M} [2 Z_{k-1}/(2k+1) + tau_k (H_k + 2/(2k+1) - 1/(3k+1))]
# (the tau-form proved by the parametric WZ pair) and (2) the observed relation A''' - A'' == q_p(2)^2 - Li2(-2) (mod p).
import sys
from sympy import primerange, binomial as C
def Li2(x, p): return sum(pow(x, k, p)*pow(k, -2, p) for k in range(1, p)) % p
lo, hi = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (7, 300)
bad = []; n = 0
for p in primerange(max(lo, 7), hi):
    h = (p-1)//2; inv = lambda a: pow(a % p, -1, p)
    Hn = [0]
    for t in range(1, p): Hn.append((Hn[-1]+inv(t)) % p)
    A2 = A3 = 0
    for M in range(1, h+1):
        c = 2*(-1)**M*inv(M*int(C(h, M) % p))
        for j in range(M):
            w = c*pow(2, j, p)*int(C(2*M-1, j) % p)*int(C(h, j) % p)
            A2 += w*Hn[j]; A3 += w*Hn[2*M-1-j]
    tau = [(3*k+1)*pow(8, k, p)*int(C(h, k) % p)**3 % p for k in range(h+1)]
    e = [0]+[inv(M*int(C(h, M) % p))**2 for M in range(1, h+1)]
    Y = 0; Zm1 = 0; A3t = 0
    for M in range(1, h+1):
        k = M-1
        Y = (Y+2*Zm1*inv(2*k+1)+tau[k]*(Hn[k]+2*inv(2*k+1))-pow(8, k, p)*int(C(h, k) % p)**3) % p   # tau_k/(3k+1) taken exactly
        Zm1 = (Zm1+tau[k]) % p
        A3t += e[M]*Y
    q2 = ((pow(2, p-1, p*p)-1)//p) % p
    n += 1
    if (A3-A3t) % p: bad.append(('tau-form', p))
    if (A3-A2-(q2*q2-Li2(p-2, p))) % p: bad.append(('relation', p))
print(n, 'primes', lo, '<= p <', hi, ' failures:', bad)
