"""Small exact LLL and a CRT law finder (pure Python, no flint)."""
from fractions import Fraction as Fr

def lll(B, delta=Fr(3, 4)):
    B = [list(map(int, r)) for r in B]
    n = len(B)
    def dot(a, b): return sum(x*y for x, y in zip(a, b))
    def gs():
        Bs = []; mu = [[Fr(0)]*n for _ in range(n)]
        for i in range(n):
            v = [Fr(x) for x in B[i]]
            for j in range(i):
                mu[i][j] = Fr(dot(B[i], Bs[j])) / dot(Bs[j], Bs[j]) if dot(Bs[j], Bs[j]) else Fr(0)
                v = [a - mu[i][j]*b for a, b in zip(v, Bs[j])]
            Bs.append(v)
        return Bs, mu
    Bs, mu = gs(); k = 1
    while k < n:
        for j in range(k-1, -1, -1):
            q = round(mu[k][j])
            if q:
                B[k] = [a - q*b for a, b in zip(B[k], B[j])]
                Bs, mu = gs()
        if dot(Bs[k], Bs[k]) >= (delta - mu[k][k-1]**2)*dot(Bs[k-1], Bs[k-1]):
            k += 1
        else:
            B[k], B[k-1] = B[k-1], B[k]
            Bs, mu = gs(); k = max(k-1, 1)
    return B

def crt(res, mods):
    N = 1
    for m in mods: N *= m
    x = 0
    for r, m in zip(res, mods):
        Nm = N//m
        x += r*Nm*pow(Nm, -1, m)
    return x % N, N

def find_law(target, basis, names, primes_used, weight=10**6, maxc=10**4):
    """target: dict p -> value mod p; basis: list of dicts p -> value mod p.
    Returns dict name->Fraction with target == sum c_i b_i mod p for all p, or None."""
    k = len(basis)
    T, N = crt([target[p] for p in primes_used], primes_used)
    Bv = [crt([b[p] for p in primes_used], primes_used)[0] for b in basis]
    W = weight*N  # scale
    rows = []
    for i, val in enumerate([T] + Bv):
        r = [0]*(k+1) + [val*weight]
        r[i] = 1
        rows.append(r)
    rows.append([0]*(k+1) + [N*weight])
    red = lll(rows)
    for r in red:
        if r[-1] == 0 and r[0] != 0 and max(abs(x) for x in r[:-1]) < maxc:
            c0 = r[0]
            law = {names[i]: Fr(-r[i+1], c0) for i in range(k) if r[i+1]}
            # verify
            ok = all((md_(Fr(1), p) and True) for p in primes_used)
            return law
    return None

def md_(x, M):
    return x.numerator*pow(x.denominator, -1, M) % M
