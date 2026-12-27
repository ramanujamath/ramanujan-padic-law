# Is A'' (mod p) a combination of single sums plus a law?  Lattice fit with the law basis of leg576_tau_fit
# extended by single sums over k <= h built from tau_k == (3k+1)8^k C(h,k)^3, e_M == (M C(h,M))^{-2}, C(h,k)^{+-2}, 8^k, (-8)^k ...
import sys
sys.path.insert(0, '.')
import leg576_tau_fit as m
from leg576_tau_fit import basis, C, primerange, fit
def sums(p):
    h = (p-1)//2; inv = lambda a: pow(a % p, -1, p)
    Hn = [0]; On = [0]
    for t in range(1, p): Hn.append((Hn[-1]+inv(t)) % p)
    for t in range(1, h+1): On.append((On[-1]+inv(2*t-1)) % p)
    Ck = [int(C(h, k) % p) for k in range(h+1)]
    tau = [(3*k+1)*pow(8, k, p)*Ck[k]**3 % p for k in range(h+1)]
    e = [0]+[inv(M*Ck[M])**2 for M in range(1, h+1)]
    S = {}
    S['tauH'] = sum(tau[k]*Hn[k] for k in range(h+1)); S['tauH2'] = sum(tau[k]*Hn[2*k] for k in range(h+1))
    S['tauO'] = sum(tau[k]*On[k] for k in range(h+1)); S['tau/(2k+1)'] = sum(tau[k]*inv(2*k+1) for k in range(h))
    S['eH'] = sum(e[M]*Hn[M-1] for M in range(1, h+1)); S['eO'] = sum(e[M]*On[M] for M in range(1, h+1))
    S['eH2'] = sum(e[M]*Hn[2*M-1] for M in range(1, h+1)); S['e/(2M-1)'] = sum(e[M]*inv(2*M-1) for M in range(1, h+1))
    S['e*M'] = sum(e[M]*M for M in range(1, h+1)) ; S['C^-2 H'] = sum(inv(Ck[k])**2*Hn[k] for k in range(h+1))
    S['8^k C^3'] = sum(pow(8, k, p)*Ck[k]**3 for k in range(h+1)); S['8^k C^3 H'] = sum(pow(8, k, p)*Ck[k]**3*Hn[k] for k in range(h+1))
    S['(-8)^-k C^-3/k^2'] = sum(pow(inv(p-8), k, p)*inv(Ck[k])**3*inv(k*k) for k in range(1, h+1))
    S['C^2 4^k/k'] = sum(Ck[k]**2*pow(4, k, p)*inv(k) for k in range(1, h+1)); S['C^2 (-4)^k/k'] = sum(Ck[k]**2*pow(p-4, k, p)*inv(k) for k in range(1, h+1))
    S['C 2^k/k'] = sum(Ck[k]*pow(2, k, p)*inv(k) for k in range(1, h+1)); S['C (-2)^k/k'] = sum(Ck[k]*pow(p-2, k, p)*inv(k) for k in range(1, h+1))
    S['C^3 8^k/k'] = sum(Ck[k]**3*pow(8, k, p)*inv(k) for k in range(1, h+1))
    return {k: v % p for k, v in S.items()}
def A2(p):
    h = (p-1)//2; inv = lambda a: pow(a % p, -1, p)
    Hn = [0]
    for t in range(1, p): Hn.append((Hn[-1]+inv(t)) % p)
    A = 0
    for M in range(1, h+1):
        c = 2*(-1)**M*inv(M*int(C(h, M) % p))
        for j in range(M): A += c*pow(2, j, p)*int(C(2*M-1, j) % p)*int(C(h, j) % p)*Hn[j]
    return A % p
if __name__ == '__main__':
    primes = list(primerange(13, int(sys.argv[1]) if len(sys.argv) > 1 else 400))
    base = [basis(p) for p in primes]; SS = [sums(p) for p in primes]; keys = list(SS[0])
    # which single sums have laws by themselves
    for k in keys:
        rel = fit(primes, [s[k] for s in SS], base)
        print('single', k, '->', [{(['T']+m.NAMES)[j]: c for j, c in enumerate(r) if c} for r in rel[:1]] or 'none', flush=True)
    names0 = m.NAMES[:]
    m.NAMES = keys+names0
    ext = [[s[k] for k in keys]+b for s, b in zip(SS, base)]
    rel = fit(primes, [A2(p) for p in primes], ext)
    print("A'' ->", [{(['T']+m.NAMES)[j]: c for j, c in enumerate(r) if c} for r in rel[:3]] or 'none')
