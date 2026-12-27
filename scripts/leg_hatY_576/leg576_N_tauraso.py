# Route 2 for (N): reciprocal central binomial sums.  Mod p, c_M = 2(-1)^M/(M C(h,M)) == 2 * 4^M/(M C(2M,M)), and the
# inner sum I_j = sum_{M>j} c_M C(2M-1,j) is a polynomial-weighted partial sum of 4^M/(M C(2M,M)), whose 1/M part is
# T_n = sum_{M<=n} 4^M/(M C(2M,M)).  Test whether (N)'s left side A'' - K_p is a combination (plus a law) of
#   S1 = sum_j (-2)^j C(h,j) H_j T_j,  S2 = T_h * sum_j (-2)^j C(h,j) H_j,  S3 = sum_j (-2)^j C(h,j) T_j,
#   S4 = sum_j 2^j C(h,j) H_j 4^j/C(2j,j) ... and a few companions.
import sys
sys.path.insert(0, '.')
import leg576_tau_fit as m
from leg576_tau_fit import basis, C, primerange, fit
from leg576_A2_single import A2
def extra(p):
    h = (p-1)//2; inv = lambda a: pow(a % p, -1, p)
    Hn = [0]
    for t in range(1, p): Hn.append((Hn[-1]+inv(t)) % p)
    Ck = [int(C(h, k) % p) for k in range(h+1)]
    c2 = lambda n: int(C(2*n, n) % p)
    T = [0]*(h+1)
    for M in range(1, h+1): T[M] = (T[M-1]+pow(4, M, p)*inv(M*c2(M))) % p
    K = sum(Ck[k]**2*Hn[k]*inv(k) for k in range(1, h+1)) % p
    S = {}
    S['S1'] = sum(pow(p-2, j, p)*Ck[j]*Hn[j]*T[j] for j in range(h+1)) % p
    S['S2'] = T[h]*sum(pow(p-2, j, p)*Ck[j]*Hn[j] for j in range(h+1)) % p
    S['S3'] = sum(pow(p-2, j, p)*Ck[j]*T[j] for j in range(h+1)) % p
    S['S4'] = sum(pow(2, j, p)*Ck[j]*Hn[j]*pow(4, j, p)*inv(c2(j)) for j in range(h+1)) % p
    S['S5'] = sum(pow(p-2, j, p)*Ck[j]*Hn[j] for j in range(h+1)) % p
    S['T_h'] = T[h]
    S['S6'] = sum(pow(2, j, p)*Ck[j]*Hn[j]*pow(4, j+1, p)*inv((j+1)*c2(j+1)) for j in range(h)) % p
    return S, K
if __name__ == '__main__':
    primes = list(primerange(13, int(sys.argv[1]) if len(sys.argv) > 1 else 400))
    base = [basis(p) for p in primes]
    EX = [extra(p) for p in primes]; keys = list(EX[0][0])
    for k in keys:
        rel = fit(primes, [e[0][k] for e in EX], base)
        print('single', k, '->', [{(['T']+m.NAMES)[j]: c for j, c in enumerate(r) if c} for r in rel[:1]] or 'none', flush=True)
    names0 = m.NAMES[:]; m.NAMES = keys+names0
    ext = [[e[0][k] for k in keys]+b for e, b in zip(EX, base)]
    tgt = [(A2(p)-e[1]) % p for p, e in zip(primes, EX)]
    rel = fit(primes, tgt, ext)
    print("A''-K ->", [{(['T']+m.NAMES)[j]: c for j, c in enumerate(r) if c} for r in rel[:3]] or 'none')
