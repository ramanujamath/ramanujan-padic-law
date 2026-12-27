# Second round: A'' against weight-2 single sums of central-binomial-squared type (mod p), Leg32 at 1/576.
#   C(h,k)^2 == C(2k,k)^2/16^k,  e_M == (M C(h,M))^{-2} == 16^M/(M^2 C(2M,M)^2)  (mod p).
import sys
sys.path.insert(0, '.')
import leg576_tau_fit as m
from leg576_tau_fit import basis, C, primerange, fit
from leg576_A2_single import A2
def sums(p):
    h = (p-1)//2; inv = lambda a: pow(a % p, -1, p)
    Hn = [0]; H2 = [0]; On = [0]
    for t in range(1, p): Hn.append((Hn[-1]+inv(t)) % p); H2.append((H2[-1]+inv(t*t)) % p)
    for t in range(1, h+1): On.append((On[-1]+inv(2*t-1)) % p)
    Ck = [int(C(h, k) % p) for k in range(h+1)]
    c2 = [Ck[k]**2 % p for k in range(h+1)]
    e = [0]+[inv(M*Ck[M])**2 for M in range(1, h+1)]
    S = {}
    S['c2 H'] = sum(c2[k]*Hn[k] for k in range(h+1)); S['c2 O'] = sum(c2[k]*On[k] for k in range(h+1))
    S['c2 H^2'] = sum(c2[k]*Hn[k]**2 for k in range(h+1)); S['c2 H(2)'] = sum(c2[k]*H2[k] for k in range(h+1))
    S['c2 O^2'] = sum(c2[k]*On[k]**2 for k in range(h+1)); S['c2 H O'] = sum(c2[k]*Hn[k]*On[k] for k in range(h+1))
    S['c2 H2k'] = sum(c2[k]*Hn[2*k] for k in range(h+1)); S['c2/k^2'] = sum(c2[k]*inv(k*k) for k in range(1, h+1))
    S['c2 H/k'] = sum(c2[k]*Hn[k]*inv(k) for k in range(1, h+1)); S['c2/k'] = sum(c2[k]*inv(k) for k in range(1, h+1))
    S['e H^2'] = sum(e[M]*Hn[M-1]**2 for M in range(1, h+1)); S['e H(2)'] = sum(e[M]*H2[M-1] for M in range(1, h+1))
    S['e O^2'] = sum(e[M]*On[M]**2 for M in range(1, h+1)); S['e H O'] = sum(e[M]*Hn[M-1]*On[M] for M in range(1, h+1))
    S['e H'] = sum(e[M]*Hn[M-1] for M in range(1, h+1)); S['e O'] = sum(e[M]*On[M] for M in range(1, h+1))
    S['(-1)^k c2 H'] = sum((-1)**k*c2[k]*Hn[k] for k in range(h+1)); S['(-1)^k c2 O'] = sum((-1)**k*c2[k]*On[k] for k in range(h+1))
    S['(-1)^k e H'] = sum((-1)**M*e[M]*Hn[M-1] for M in range(1, h+1)); S['(-1)^k e'] = sum((-1)**M*e[M] for M in range(1, h+1))
    return {k: v % p for k, v in S.items()}
if __name__ == '__main__':
    primes = list(primerange(13, int(sys.argv[1]) if len(sys.argv) > 1 else 460))
    base = [basis(p) for p in primes]; SS = [sums(p) for p in primes]; keys = list(SS[0])
    for k in keys:
        rel = fit(primes, [s[k] for s in SS], base)
        if rel: print('single', k, '->', {(['T']+m.NAMES)[j]: c for j, c in enumerate(rel[0]) if c}, flush=True)
    names0 = m.NAMES[:]; m.NAMES = keys+names0
    ext = [[s[k] for k in keys]+b for s, b in zip(SS, base)]
    rel = fit(primes, [A2(p) for p in primes], ext)
    print("A'' ->", [{(['T']+m.NAMES)[j]: c for j, c in enumerate(r) if c} for r in rel[:3]] or 'none')
