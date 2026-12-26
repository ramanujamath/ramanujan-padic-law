# Lattice fits mod p for A' in tau-form and for single harmonic sums built from
# tau_k = (3k+1)C(2k,k)^3(-8)^{-k} == (3k+1) 8^k C(h,k)^3 and e_M = 16^M/(M^2 C(2M,M)^2) == 1/(M C(h,M))^2  (mod p).
import math, sys, flint
from sympy import primerange, binomial as C, bernoulli, Rational, kronecker_symbol as kr
def Li2(x, p): return sum(pow(x, k, p)*pow(k, -2, p) for k in range(1, p)) % p
def Lchi(p, D):
    f = abs(D); n = p-2
    B = sum(kr(D, a)*bernoulli(n, Rational(a, f)) for a in range(1, f+1))*Rational(f)**(n-1)
    v = -B/n; return int(v.p*pow(int(v.q), -1, p)) % p
NAMES = ['q2^2', 'q3^2', 'q2q3', 'Li(-2)', 'Li(2/3)', 'Li(1/3)', 'Li(3/4)', 'Li(-1/3)', 'Li(-1/8)', 'Li(1/2)*0+Li(-1/2)', 'Li(1/4)', 'Li(1/9)',
         'chi4L4', 'chi3L3', 'chi8L8', 'chi12L12']
def basis(p):
    inv = lambda a: pow(a % p, -1, p); q = lambda a: ((pow(a, p-1, p*p)-1)//p) % p
    i3 = inv(3)
    return [q(2)**2, q(3)**2, q(2)*q(3), Li2(p-2, p), Li2(2*i3, p), Li2(i3, p), Li2(3*inv(4), p), Li2(p-i3, p), Li2(p-inv(8), p),
            Li2(p-inv(2), p), Li2(inv(4), p), Li2(inv(9), p),
            kr(-4, p)*Lchi(p, -4), kr(-3, p)*Lchi(p, -3), kr(8, p)*Lchi(p, 8), kr(12, p)*Lchi(p, 12)]
def targets(p):
    h = (p-1)//2; inv = lambda a: pow(a % p, -1, p)
    Hn = [0]; On = [0]
    for t in range(1, p): Hn.append((Hn[-1]+inv(t)) % p)
    for t in range(1, h+1): On.append((On[-1]+inv(2*t-1)) % p)
    tau = [(3*k+1)*pow(8, k, p)*int(C(h, k) % p)**3 % p for k in range(h+1)]
    e = [0]+[inv(M*int(C(h, M) % p))**2 for M in range(1, h+1)]
    Ehat = [0]*(h+1)
    for M in range(1, h+1): Ehat[M] = (Ehat[M-1]+e[M]*Hn[M-1]) % p
    Aprime = (-inv(2)*sum(tau[k]*Ehat[k] for k in range(h+1))) % p
    return {"A'(tau form)": Aprime,
            'S_H=sum tau_k H_k': sum(tau[k]*Hn[k] for k in range(h+1)) % p,
            'S_2=sum tau_k H_2k': sum(tau[k]*Hn[2*k] for k in range(h+1)) % p,
            'S_O=sum tau_k O_k': sum(tau[k]*On[k] for k in range(h+1)) % p,
            'E_H=sum e_M H_{M-1}': Ehat[h],
            'E_O=sum e_M O_M': sum(e[M]*On[M] for M in range(1, h+1)) % p}
def fit(primes, vals, base):
    N = math.prod(primes)
    def crt(vs):
        x = 0
        for p, v in zip(primes, vs): Np = N//p; x = (x+int(v)*Np*pow(Np, -1, p)) % N
        return int(x)
    vecs = [crt(vals)]+[crt([b[i] for b in base]) for i in range(len(NAMES))]
    n = len(vecs); rows = []
    for i, v in enumerate(vecs):
        r = [0]*n; r[i] = 1; rows.append(r+[v])
    rows.append([0]*n+[N])
    B = flint.fmpz_mat(rows).lll(); out = []
    for r in range(B.nrows()):
        row = [int(B[r, c]) for c in range(n+1)]
        if row[-1] == 0 and row[0] != 0 and max(abs(x) for x in row) < 10**4: out.append(row[:n])
    return out
if __name__ == '__main__':
    primes = list(primerange(13, int(sys.argv[1]) if len(sys.argv) > 1 else 300))
    base = [basis(p) for p in primes]; T = [targets(p) for p in primes]
    for key in T[0]:
        rel = fit(primes, [t[key] for t in T], base)
        print(key, '->', [{(['T']+NAMES)[i]: c for i, c in enumerate(r) if c} for r in rel[:2]] or 'no law found')
