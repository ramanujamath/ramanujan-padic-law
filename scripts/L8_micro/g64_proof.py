# (G64) at 1/64, brief D, round 1 (2026-12-30): the truncation value S_A.
# S_A = sum_{i<=m} (8i+1) v_i (p==1 mod 4, m=(p-1)/4) or sum_{i<=m} (8i+5) v'_i (p==3 mod 4, m=(p-3)/4),
# v_i = 9^i (1/4)_i^3/(i!(1/2)_i(3/4)_i), v'_i = 9^i (3/4)_i^3/(i!(3/2)_i(5/4)_i).
# Checks, in exact arithmetic:
#  (1) the two WZ pairs (a=1/4, a=3/4) at random rational k and at integer k;
#  (2) the exact identity S_A = T + X + sum_{k=1}^m G(m+1,k) for every prime;
#  (3) v_p(G(m+1,k)) >= 2 for 1<=k<=m;
#  (4) T == Psi (mod p^2), Psi the Pfaff-Saalschutz value of the perturbed terminating series;
#  (5) Psi/p == -Gamma_p(1/4)^{-4} (p==1 mod 4), == Gamma_p(1/4)^4/24 (p==3 mod 4)  (mod p);
#  (6) X == 0 (mod p^2)   [numerical: the one input that is not proved];
#  (7) the S_A law itself;
#  (8) X_p/p mod p termwise equal to c*binom(n-1,m-n)(4n+m)(-36)^n/binom(m+n,m+1) (p==1 mod 4),
#      c*(n-1)binom(n-2,m-n)(4n+m+1)(-36)^n/binom(m+n+1,m+2) (p==3 mod 4), and the binomial sum == 0 mod p.
import sys, random
from fractions import Fraction as Fr
from sympy import primerange
def poch(a, n):
    r = Fr(1)
    if n >= 0:
        for j in range(n): r *= a + j
    else:
        for j in range(1, -n+1): r /= a - j
    return r
def red(x, M): return x.numerator*pow(x.denominator, -1, M) % M
def vp(x, p):
    if x == 0: return 10**9
    a, b, c = x.numerator, x.denominator, 0
    while a % p == 0: a //= p; c += 1
    while b % p == 0: b //= p; c -= 1
    return c
H, Q1, Q3 = Fr(1, 2), Fr(1, 4), Fr(3, 4)
# ---- pair for a = 1/4 (p == 1 mod 4) and a = 3/4 (p == 3 mod 4) ----
PAIRS = {
 1: dict(a=Q1, c0=1, dens=lambda k: (1+Fr(3,2)*k, H+Fr(3,2)*k, Q3),
         Nr=lambda k: Fr(9*(2*k-1)*(4*k-3)**2, 32*k*(3*k-1)*(3*k-2)),          # N(k)/N(k-1)
         N=lambda k: poch(H,k)*poch(Q1,k)**2/(poch(Fr(1),k)*poch(Fr(1,3),k)*poch(Fr(2,3),k)),
         q=lambda n, k: Fr((4*n-1)*(4*n-3), 3*(2*k-1))),
 3: dict(a=Q3, c0=5, dens=lambda k: (1+Fr(3,2)*k, Fr(3,2)+Fr(3,2)*k, Fr(5,4)),
         Nr=lambda k: Fr(9*(2*k-1)*(4*k-1)**2, 32*k*(3*k-1)*(3*k+1)),
         N=lambda k: poch(H,k)*poch(Q3,k)**2/(poch(Fr(1),k)*poch(Fr(2,3),k)*poch(Fr(4,3),k)),
         q=lambda n, k: Fr((4*n-1)*(4*n+1), 3*(2*k-1))),
}
def U(P, n, k):
    a = P['a']; d = P['dens'](k)
    return Fr(9)**n*poch(a, n)*poch(a+k, n)**2/(poch(d[0], n)*poch(d[1], n)*poch(d[2], n))
def Ft(P, n, k): return (8*n+6*k+P['c0'])*U(P, n, k)          # F = N(k) Ft
def Gt(P, n, k): return P['q'](n, k)*U(P, n-1, k)              # G = N(k) Gt
def F(P, n, k): return P['N'](k)*Ft(P, n, k)
def G(P, n, k): return P['N'](k)*Gt(P, n, k)
def check_wz():
    bad = 0
    for r in (1, 3):
        P = PAIRS[r]
        for _ in range(40):
            k = Fr(random.randint(1, 80), random.randint(1, 13)) + Fr(1, 1009)
            for n in range(9):
                bad += Ft(P, n, k-1) - P['Nr'](k)*Ft(P, n, k) != P['Nr'](k)*(Gt(P, n+1, k) - Gt(P, n, k))
        for k in range(1, 9):
            for n in range(12): bad += F(P, n, k-1) - F(P, n, k) != G(P, n+1, k) - G(P, n, k)
    return bad

def check_wz_symbolic():
    """Divide the WZ relation by H(n,k)=N(k)36^n(a)_n(a+k)_n^2/((b+3k)_{2n}(a+1/2)_n), b=1 (a=1/4), b=2 (a=3/4):
    all ratios are rational in n,k, and the relation becomes a rational-function identity, checked by sympy."""
    import sympy as sp
    n, k = sp.symbols('n k')
    out = []
    for a, b, Nr, e in [(sp.Rational(1,4), 1, 9*(2*k-1)*(4*k-3)**2/(32*k*(3*k-1)*(3*k-2)), (4*n-1)*(4*n-3)),
                        (sp.Rational(3,4), 2, 9*(2*k-1)*(4*k-1)**2/(32*k*(3*k-1)*(3*k+1)), (4*n-1)*(4*n+1))]:
        Fk = 8*n+6*k+8*a-1
        x = b+3*k+2*n
        Fk1 = (1/Nr)*(8*n+6*(k-1)+8*a-1)*((a+k-1)/(a+k+n-1))**2*(x-3)*(x-2)*(x-1)/((b+3*k-3)*(b+3*k-2)*(b+3*k-1))
        Gn = e/(3*(2*k-1))*sp.Rational(1,36)*(x-2)*(x-1)*(a+sp.Rational(1,2)+n-1)/((a+n-1)*(a+k+n-1)**2)
        Gn1 = e.subs(n, n+1)/(3*(2*k-1))
        out.append(sp.simplify(sp.together(Fk1 - Fk - (Gn1 - Gn))) == 0)
    return out
def gam_mod(num, den, p):              # Gamma_p(num/den) mod p (Morita), via the residue in {1..p}
    x = num*pow(den, -1, p) % p or p; f = 1
    for i in range(1, x): f = f*i % p
    return (-1)**x*f % p
def data(p):
    r = 1 if p % 4 == 1 else 3; P = PAIRS[r]; m = (p-1)//4 if r == 1 else (p-3)//4
    SA = sum(F(P, n, 0) for n in range(m+1))
    if r == 1:
        s = lambda k: poch(-H, k)*poch(Q1, k)**2/(poch(Fr(1), k)*poch(Fr(1,3), k)*poch(Fr(2,3), k))
        T = sum(s(k) for k in range(m+1))
        Psi = poch(Fr(1,12)-Fr(p,4), m)*poch(Fr(5,6), m)/(poch(Fr(1,3), m)*poch(Fr(7,12)-Fr(p,4), m))
        law = -pow(pow(gam_mod(1, 4, p), 4, p), -1, p) % p
    else:
        s = lambda k: poch(-H, k)*poch(Q3, k)**2/(poch(Fr(1), k)*poch(Fr(2,3), k)*poch(Fr(4,3), k))
        T = 5*sum(s(k) for k in range(m+1))
        Psi = 5*poch(-Fr(1,12)-Fr(p,4), m)*poch(Fr(7,6), m)/(poch(Fr(2,3), m)*poch(Fr(5,12)-Fr(p,4), m))
        law = pow(gam_mod(1, 4, p), 4, p)*pow(24, -1, p) % p
    X = sum(F(P, n, m) for n in range(1, m+1))
    Gb = [G(P, m+1, k) for k in range(1, m+1)]
    return SA, T, X, Gb, Psi, law

def elementary(p):
    """X_p/p mod p, termwise, against the binomial form of the proposition (with its explicit unit constant)."""
    from math import comb, factorial
    r = 1 if p % 4 == 1 else 3; P = PAIRS[r]; m = (p-1)//4 if r == 1 else (p-3)//4
    ok = True; S = 0
    for n in range(1, m+1):
        if r == 1:
            b = comb(n-1, m-n)*(4*n+m)*pow(-36, n, p)*pow(comb(m+n, m+1), -1, p) % p
            c = (-1)**m*red(P['N'](m), p)*pow(8*(m+1), -1, p) % p
        else:
            b = (n-1)*comb(n-2, m-n)*(4*n+m+1)*pow(-36, n, p)*pow(comb(m+n+1, m+2), -1, p) % p if n >= 2 else 0
            c = -red(P['N'](m), p)*factorial(m)*factorial(m+1)*factorial(3*m+1)*pow(8*factorial(m+2), -1, p) % p
        f = red(F(P, n, m), p*p)
        ok &= f % p == 0 and (f//p - c*b) % p == 0
        S = (S + b) % p
    return ok, S == 0
if __name__ == '__main__':
    PMIN = int(sys.argv[1]) if len(sys.argv) > 1 else 11
    PMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 400
    print('(1) WZ identity: symbolic', check_wz_symbolic(), '; failures at random points:', check_wz())
    c = dict(n=0, exact=0, gb=0, saal=0, gam=0, X=0, SA=0, el=0, elS=0)
    for p in primerange(PMIN, PMAX):
        SA, T, X, Gb, Psi, law = data(p); P2 = p*p; c['n'] += 1
        c['exact'] += SA == T + X + sum(Gb)
        c['gb'] += min(vp(g, p) for g in Gb) >= 2
        c['saal'] += red(T, P2) == red(Psi, P2)
        c['gam'] += vp(Psi, p) >= 1 and red(Psi/p, p) == law
        c['X'] += red(X, P2) == 0
        c['SA'] += red(SA, P2) == p*law
        e1, e2 = elementary(p); c['el'] += e1; c['elS'] += e2
    n = c['n']
    print(f"primes {PMIN}<=p<{PMAX}: {n}")
    print(f"(2) S_A = T + X + sum G(m+1,k) exactly: {c['exact']}/{n}")
    print(f"(3) v_p(G(m+1,k)) >= 2 for all k: {c['gb']}/{n}")
    print(f"(4) T == Psi mod p^2 (perturbed Pfaff-Saalschutz): {c['saal']}/{n}")
    print(f"(5) Psi/p == Gamma_p law mod p: {c['gam']}/{n}")
    print(f"(6) X == 0 mod p^2 [numerical]: {c['X']}/{n}")
    print(f"(7) S_A law mod p^2: {c['SA']}/{n}")
    print(f"(8) X_p/p == c * (binomial term), termwise mod p: {c['el']}/{n};  binomial sum == 0 mod p [numerical]: {c['elS']}/{n}")
