# Split A''' == sum_M e_M Y_M (mod p) into pieces and fit laws for each (Leg32 at 1/576):
#   D1 = sum_M e_M sum_{k<M} Z_{k-1}/(2k+1),  D2a = sum_M e_M sum_{k<M} tau_k H_k,
#   D2b = sum_M e_M sum_{k<M} tau_k/(2k+1),   D3 = sum_M e_M sum_{k<M} tau_k/(3k+1).
#   A''' = 2 D1 + D2a + 2 D2b - D3.
import sys
sys.path.insert(0, '.')
from leg576_tau_fit import basis, fit, NAMES, C, primerange
def pieces(p):
    h = (p-1)//2; inv = lambda a: pow(a % p, -1, p)
    Hn = [0]
    for t in range(1, p): Hn.append((Hn[-1]+inv(t)) % p)
    tau = [(3*k+1)*pow(8, k, p)*int(C(h, k) % p)**3 % p for k in range(h+1)]
    tdiv = [pow(8, k, p)*int(C(h, k) % p)**3 % p for k in range(h+1)]
    e = [0]+[inv(M*int(C(h, M) % p))**2 for M in range(1, h+1)]
    Zm1 = 0; acc = [0, 0, 0, 0]; D = [0, 0, 0, 0]
    for k in range(h):
        inc = [Zm1*inv(2*k+1), tau[k]*Hn[k], tau[k]*inv(2*k+1), tdiv[k]]
        Zm1 = (Zm1+tau[k]) % p
        for i in range(4): acc[i] = (acc[i]+inc[i]) % p; D[i] = (D[i]+e[k+1]*acc[i]) % p
    return D
if __name__ == '__main__':
    primes = list(primerange(13, int(sys.argv[1]) if len(sys.argv) > 1 else 300))
    base = [basis(p) for p in primes]; P = [pieces(p) for p in primes]
    for i, nm in enumerate(['D1', 'D2a', 'D2b', 'D3']):
        rel = fit(primes, [x[i] for x in P], base)
        print(nm, '->', [{(['T']+NAMES)[j]: c for j, c in enumerate(r) if c} for r in rel[:2]] or 'none')
    for combo, nm in [((2, 0, 0, -1), '2D1-D3'), ((0, 1, 2, 0), 'D2a+2D2b'), ((2, 0, 2, 0), '2D1+2D2b'), ((0, 1, 0, -1), 'D2a-D3'), ((2, 1, 0, 0), '2D1+D2a')]:
        rel = fit(primes, [sum(c*v for c, v in zip(combo, x)) % p for x, p in zip(P, primes)], base)
        print(nm, '->', [{(['T']+NAMES)[j]: c for j, c in enumerate(r) if c} for r in rel[:1]] or 'none')
