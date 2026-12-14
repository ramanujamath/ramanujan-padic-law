"""Closed form for the p^3 anomaly of the C-family series (finite-sum form of Observation obs:rho).

C-family:  v_n = C(2n,n) u_n,  u = Zagier sequence (a,b,c):
    (n+1)^2 u_{n+1} = (a n^2 + a n + b) u_n - c n^2 u_{n-1}.
v satisfies the third-order recurrence
    n^3 v_n = 2(2n-1)(a m^2 + a m + b) v_{n-1} - 4c m (4m^2-1) v_{n-2},   m = n-1.
Let s_k (mod p) be the solution of the SAME recurrence for k >= 2 with s_0 = 0, s_1 = 1
("second solution", an inhomogeneous solution D s = x).

Claims checked here
 (1) [Frobenius defect]  rho_p(x) = x^p (alpha_p P_p(x) + beta_p s_p(x))  (mod p),
     beta_p = -4 c u_{p-1}  (u_{p-1} = +-1 mod p),  P_p = sum_{n<p} v_n x^n.
     (toy family (2,1,1): s_k = C(2k,k) H_k^(2) / 2, alpha_p = 0.)
 (2) [anomaly]  for every anomalous C-family series S_p = sum_{n<p} (A+Bn) v_n z^n,
         S_p == A chi(p) p + 4 c u_{p-1} z ((A+B theta) s_p)(z) p^2   (mod p^3),
     i.e.  chi(p) X_p == 4 c u_{p-1} z sum_{k<p} (A+Bk) s_k z^k  (mod p).
     (The alpha_p term drops out because (A+B theta)P_p(z) == 0 mod p.)
Run in an environment with sympy (anomalous_catalogue imports it)."""
import os, sys
from math import comb
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

FAMS = {'6A (7,2,-8)': (7, 2, -8), '(10,3,9)': (10, 3, 9), 'L5 (11,3,-1)': (11, 3, -1), 'L8 (12,4,32)': (12, 4, 32),
        '(17,6,72)': (17, 6, 72), 'L9 (9,3,27)': (9, 3, 27), 'Leg (32,12,256)': (32, 12, 256), 'Leg (54,21,729)': (54, 21, 729)}

def zag(a, b, c, K):
    u = [1, b]
    for n in range(1, K): u.append(((a*n*n + a*n + b)*u[n] - c*n*n*u[n-1]) // ((n+1)**2))
    return u

def second_solution(a, b, c, p):
    s = [0, 1]
    for k in range(2, p):
        m = k - 1
        s.append((2*(2*k-1)*(a*m*m + a*m + b)*s[k-1] - 4*c*m*(4*m*m - 1)*s[k-2]) * pow(k**3, -1, p) % p)
    return s

def md(x, M): x = Fr(x); return x.numerator * pow(x.denominator, -1, M) % M
def leg(a, p): r = pow(a % p, (p-1)//2, p); return 0 if r == 0 else (1 if r == 1 else -1)
def primes(a, b): return [q for q in range(a, b) if q > 1 and all(q % d for d in range(2, int(q**.5)+1))]

def check_rho(pmax=32):
    import h1_frobenius as H
    red = lambda x, k=0: md(Fr(x) / p**k, p)
    out = {}
    for nm, (a, b, c) in list(FAMS.items()) + [('toy (2,1,1)', (2, 1, 1))]:
        ok = 0; n = 0
        for p in primes(13, pmax):
            if c % p == 0: continue
            Phi, G, F = H.frob(a, b, c, p, 2*p + 1)
            rho = [red(Phi[0][0][k] - G[0][k], 2) for k in range(2*p + 1)]
            u = zag(a, b, c, p + 1); v = [comb(2*k, k)*u[k] % p for k in range(p)]
            s = second_solution(a, b, c, p)
            al = rho[p]; be = (-4*c*u[p-1]) % p
            n += 1
            ok += (not any(rho[:p]) and not any(rho[2*p:]) and
                   all((rho[p+k] - al*v[k] - be*s[k]) % p == 0 for k in range(p)))
        out[nm] = (ok, n)
    return out

def check_series(pmax=80):
    import anomalous_catalogue as AC
    tot = good = 0; ser = set(); bad = []
    for i, (fam, z, A, B, D) in enumerate(AC.SERIES):
        if fam not in FAMS: continue
        a, b, c = FAMS[fam]
        for p in primes(11, pmax):
            if z.denominator % p == 0 or z.numerator % p == 0 or c % p == 0: continue
            chi = leg(D, p)
            if chi == 0: continue
            M = p**3; u = zag(a, b, c, p + 1)
            S = sum((A + B*n)*comb(2*n, n)*u[n]*pow(md(z, M), n, M) for n in range(p)) % M
            lhs = (S - A*chi*p) % M
            if lhs % (p*p): continue
            s = second_solution(a, b, c, p); zz = md(z, p)
            pred = 4*c*(u[p-1] % p)*zz*sum((A + B*k)*s[k]*pow(zz, k, p) for k in range(p)) % p
            tot += 1; ser.add(i)
            if (lhs // (p*p) - pred) % p == 0: good += 1
            else: bad.append((i, p))
    return len(ser), good, tot, bad

if __name__ == '__main__':
    print('rho_p = x^p(alpha P_p + beta s_p), beta = -4c u_{p-1}:', check_rho())
    n, g, t, bad = check_series()
    print(f'anomaly closed form: {n} series, {g}/{t} prime checks, failures {bad[:10]}')

def check_alpha(pmax=80):
    """alpha_p == 2(u_p - b)/p^2 mod p (Proposition prop:defect); also u_p == b mod p^2."""
    import h1_frobenius as H
    out = {}
    for nm, (a, b, c) in list(FAMS.items()) + [('toy (2,1,1)', (2, 1, 1))]:
        ok = n = 0
        for p in primes(13, 32):
            if c % p == 0: continue
            Phi, G, F = H.frob(a, b, c, p, p + 1)
            al = md(Fr(Phi[0][0][p] - G[0][p]) / p**2, p)
            u = zag(a, b, c, p + 1); d = u[p] - b
            n += 1; ok += d % (p*p) == 0 and (al - 2*(d // (p*p))) % p == 0
        out[nm] = (ok, n)
    return out
