"""Reduction of (L1) to m=2,3 for u_n = sum_k C(n,k) lam^(n-k) eps^k g_k, with g satisfying
 (G0) g_{jp} = g_j mod p^3,  (G1) g_{jp+r} = g_j (g_r + p j phi_r) mod p^2.
Lemma: u_{mp} = u_m + m*delta*u_{m-1} + p^2 m(m-1) [ (S1+S2) u_{m-1} + (lam^2 q^2/2 - lam S1) u_{m-2} ]  mod p^3,
 delta = u_p-u_1, q = (lam^(p-1)-1)/p, K_r = C(p-1,r-1) eps^r lam^(p-r)/r,
 S1 = sum K_r (phi_r - g_r/r - q g_r),  S2 = sum K_r g_r (q - H_{r-1}).
Checks: (a) the lemma for m<=5; (b) (L1) at m=2,3 for all 5<=p<PMAX (which with the lemma gives (L1) for all m)."""
import sys
from math import comb as C, factorial as F
from fractions import Fraction as Fr
def md(x, M): x = Fr(x); return x.numerator*pow(x.denominator, -1, M) % M
def franel(k): return sum(C(k, j)**3 for j in range(k+1))
FAM = {'(17,6,72)': (8, -1, franel, (17, 6, 72)),
       'Leg32': (16, -1, lambda k: C(2*k, k)**2, (32, 12, 256)),
       'Leg54': (27, -1, lambda k: F(3*k)//F(k)**3, (54, 21, 729))}
def useq(lam, eps, g, N):
    gs = [g(k) for k in range(N+1)]
    return [sum(C(n, k)*lam**(n-k)*eps**k*gs[k] for k in range(n+1)) for n in range(N+1)]
def phi(g, p, r):
    """phi_r from (G1) using j=1: g_{p+r} = g_1 (g_r + p phi_r) mod p^2 (g_1 is a p-unit)."""
    x = Fr(g(p+r), g(1)) - g(r)
    return Fr(md(x, p*p), 1)/p if md(x, p*p) % p == 0 else None
def check_lemma(name, p, M=5):
    lam, eps, g, _ = FAM[name]
    u = useq(lam, eps, g, M*p); P3 = p**3
    q = Fr(lam**(p-1)-1, p)
    H = [Fr(0)]
    for i in range(1, p): H.append(H[-1]+Fr(1, i))
    K = {r: Fr(C(p-1, r-1)*eps**r*lam**(p-r), r) for r in range(1, p)}
    ph = {r: phi(g, p, r) for r in range(1, p)}
    if any(v is None for v in ph.values()): return 'G1 fails'
    # (G1) for j=2,3
    for j in (2, 3):
        for r in range(1, p):
            if md(g(j*p+r) - g(j)*(g(r)+p*j*ph[r]), p*p): return f'G1 fails j={j} r={r}'
    S1 = sum(K[r]*(ph[r]-Fr(g(r), r)-q*g(r)) for r in K); S2 = sum(K[r]*g(r)*(q-H[r-1]) for r in K)
    d = u[p]-u[1]; out = []
    for m in range(1, M+1):
        pred = u[m] + m*d*u[m-1] + p*p*m*(m-1)*((S1+S2)*u[m-1] + (Fr(lam*lam, 2)*q*q-lam*S1)*u[m-2] if m >= 2 else 0)
        out.append(md(u[m*p]-pred, P3) == 0)
    return out
def l1_m23(name, PMAX):
    from sympy import primerange  # only if available
def primes(a, b):
    return [n for n in range(a, b) if n > 1 and all(n % d for d in range(2, int(n**.5)+1))]
def zag_mod(a, b, c, N):
    u = [1, b]
    for n in range(1, N):
        u.append(((a*n*n+a*n+b)*u[n]-c*n*n*u[n-1])//((n+1)**2))
    return u
if __name__ == '__main__':
    for nm in FAM:
        print(nm, [check_lemma(nm, p) for p in (7, 11, 13)])
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    for nm, (lam, eps, g, abc) in FAM.items():
        bad = []
        ps = primes(5, PMAX)
        u = zag_mod(*abc, 3*ps[-1]+1)
        for p in ps:
            P3 = p**3; d = u[p]-u[1]
            for m in (2, 3):
                if (u[m*p]-u[m]-m*m*d*u[m-1]) % P3: bad.append((p, m))
        print(nm, f'(L1) at m=2,3 for 5<=p<{PMAX}:', 'all hold' if not bad else bad, f'({len(ps)} primes)')

# ---- L9 (9,3,27): u_n = sum_i C(n,i) 3^(n-i) g_i, g_{3k} = (-1)^k (3k)!/k!^3, g_i = 0 if 3 does not divide i.
# (G1) is replaced by (G1'): g_{jp+r} = g_j (g_r + p j phi_r) + p j g_{j-1} psi_r mod p^2  (one carry when j = 1 mod 3);
# the extra term sums to p^2 m(m-1) S3 u_{m-2}, so the error still has the form p^2 m(m-1)[A u_{m-1} + B u_{m-2}].
def check_span(abc, p, M=7):
    """Is E(m) = u_{mp}-u_m-m^2 delta u_{m-1} (mod p^3) of the form p^2 m(m-1)[A u_{m-1}+B u_{m-2}] for m<=M?"""
    u = zag_mod(*abc, M*p+1); P3 = p**3; d = u[p]-u[1]
    E = {m: (u[m*p]-u[m]-m*m*d*u[m-1]) % P3 for m in range(2, M+1)}
    if any(E[m] % (p*p) for m in E): return 'E not divisible by p^2'
    e = {m: md(Fr(E[m]//(p*p), m*(m-1)), p) for m in E}
    # all e_m must lie in span of (u_{m-1}, u_{m-2}) mod p: rank test of [e, u_{m-1}, u_{m-2}]
    rows = [[e[m], u[m-1] % p, u[m-2] % p] for m in E]
    import itertools
    def det3(a, b, c): return (a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0]) + a[2]*(b[0]*c[1]-b[1]*c[0])) % p
    return all(det3(*t) == 0 for t in itertools.combinations(rows, 3))
if __name__ == '__main__':
    print('span test (all four, p=7..31):', {nm: all(check_span(abc, p) for p in primes(7, 32)) for nm, abc in
          {'(17,6,72)': (17, 6, 72), 'Leg32': (32, 12, 256), 'Leg54': (54, 21, 729), 'L9': (9, 3, 27)}.items()})
    ps = primes(5, PMAX); u = zag_mod(9, 3, 27, 4*ps[-1]+1)
    bad = [(p, m) for p in ps for m in (2, 3, 4) if (u[m*p]-u[m]-m*m*(u[p]-u[1])*u[m-1]) % p**3]
    print('L9 (L1) at m=2,3,4 for 5<=p<%d:' % PMAX, 'all hold' if not bad else bad)

# ---- per-prime certificate: (L0), (L1) at m=2,3,4, and rank 2 of {(u_{m-1},u_{m-2}) : m=2,3,4} mod p.
# With the reduction lemma this proves (L1) for all m at each such prime.
def certificate(abc, ps):
    u = zag_mod(*abc, 4*ps[-1]+1); bad = []
    for p in ps:
        P3 = p**3; d = u[p]-u[1]
        if d % (p*p): bad.append((p, 'L0')); continue
        if any((u[m*p]-u[m]-m*m*d*u[m-1]) % P3 for m in (2, 3, 4)): bad.append((p, 'L1')); continue
        vec = [(u[m-1] % p, u[m-2] % p) for m in (2, 3, 4)]
        if all((a*d2-b*c2) % p == 0 for (a, b) in vec for (c2, d2) in vec): bad.append((p, 'rank'))
    return bad
if __name__ == '__main__':
    ps = primes(5, PMAX)
    for nm, abc in {'(17,6,72)': (17, 6, 72), 'Leg32': (32, 12, 256), 'Leg54': (54, 21, 729), 'L9': (9, 3, 27)}.items():
        b = certificate(abc, ps)
        print('certificate', nm, f'5<=p<{PMAX}:', 'complete' if not b else b)
