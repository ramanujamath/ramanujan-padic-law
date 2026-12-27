# Summation by parts of A''' == sum_{M<=h} e_M Y_M (mod p), Leg32 at 1/576:
#   sum_M e_M Y_M = E_h Y_h - sum_{k<h} y_k E_k,  y_k = 2 Z_{k-1}/(2k+1) + tau_k (H_k + 2/(2k+1)) - tau_k/(3k+1),
#   E_k = sum_{M<=k} e_M,  Y_h = sum_{k<h} y_k.   Lattice fits for Y_h and R = sum_{k<h} y_k E_k.
import sys
sys.path.insert(0, '.')
from leg576_tau_fit import basis, fit, NAMES, C, primerange
import leg576_tau_fit as m
def parts(p):
    h = (p-1)//2; inv = lambda a: pow(a % p, -1, p)
    Hn = [0]
    for t in range(1, p): Hn.append((Hn[-1]+inv(t)) % p)
    tau = [(3*k+1)*pow(8, k, p)*int(C(h, k) % p)**3 % p for k in range(h+1)]
    tdiv = [pow(8, k, p)*int(C(h, k) % p)**3 % p for k in range(h+1)]     # tau_k/(3k+1)
    e = [0]+[inv(M*int(C(h, M) % p))**2 for M in range(1, h+1)]
    E = [0]*(h+1)
    for M in range(1, h+1): E[M] = (E[M-1]+e[M]) % p
    Zm1 = 0; Y = 0; R = 0; A3 = 0
    for k in range(h):
        y = (2*Zm1*inv(2*k+1)+tau[k]*(Hn[k]+2*inv(2*k+1))-tdiv[k]) % p
        Zm1 = (Zm1+tau[k]) % p
        R = (R+y*E[k]) % p; Y = (Y+y) % p
        A3 = (A3+e[k+1]*Y) % p
    return Y, R, A3, E[h]
if __name__ == '__main__':
    primes = list(primerange(13, int(sys.argv[1]) if len(sys.argv) > 1 else 300))
    base = [basis(p) for p in primes]; P = [parts(p) for p in primes]
    for idx, nm in enumerate(['Y_h', 'R=sum y_k E_k', "A'''"]):
        rel = fit(primes, [x[idx] for x in P], base)
        print(nm, '->', [{(['T']+NAMES)[i]: c for i, c in enumerate(r) if c} for r in rel[:2]] or 'none')
    print('check A3 = E_h Y_h - R:', all((x[2]-(x[3]*x[0]-x[1])) % p == 0 for x, p in zip(P, primes)))
