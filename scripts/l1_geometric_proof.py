"""Checks for the all-p proof of (L1) for Leg32 and Leg54 and for the explicit A_p, B_p
of Proposition prop:L1red (notes/proof_sketch/anomalous_series_draft.tex,
subsection "Explicit A_p, B_p, and proofs for Leg32 and Leg54").

1. Lemma l1:cheb  sum_r (-n)_r (n)_r/(2r)! * C(e+2r,r) = (-1)^n C(e,n)/2  (polynomials in e).
2. Lemma l1:harm  t(n,r)=(-1)^r C(n,r)C(n+r,r):
      sum t/r = -2H_n,  sum t/r^2 = -2H_n^2,  sum t (H_2r-H_r)/r = -H_n^(2).
3. Lemma l1:AB    explicit A_p, B_p (with phi, psi read off from data) agree with
   the A_p, B_p extracted from u_{mp}, m=2..5, for all four geometric families.
4. Leg32: the mod-p formulas used in the proof, prime by prime.
5. Leg54: Lemma lem:euler (exact, r<=10), the vanishing of Xi(a) mod p as a
   polynomial, and the congruences used in the proof of Theorem thm:L1leg54,
   prime by prime.
Run:  python3 scripts/l1_geometric_proof.py [Pmax]
"""
import sys
from fractions import Fraction as Fr
from math import comb, factorial
import sympy as sp

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 200

# ---------- 1. Chebyshev lemma ----------
e = sp.symbols('e')
for n in range(1, 16):
    lhs = sum(sp.rf(-n, r) * sp.rf(n, r) / sp.factorial(2 * r) * sp.binomial(e + 2 * r, r).expand(func=True)
              for r in range(n + 1))
    rhs = (-1) ** n * sp.binomial(e, n).expand(func=True) / 2
    assert sp.expand(sp.expand_func(lhs - rhs)) == 0, n
print('1. Chebyshev lemma: OK for n<=15')

# ---------- 2. harmonic identities ----------
def H(n, k=1): return sum((Fr(1, i ** k) for i in range(1, n + 1)), Fr(0))
def t(n, r): return (-1) ** r * comb(n, r) * comb(n + r, r)
for n in range(1, 61):
    assert sum(Fr(t(n, r), r) for r in range(1, n + 1)) == -2 * H(n)
    assert sum(Fr(t(n, r), r * r) for r in range(1, n + 1)) == -2 * H(n) ** 2
    assert sum(t(n, r) * (H(2 * r) - H(r)) / r for r in range(1, n + 1)) == -H(n, 2)
print('2. harmonic identities: OK for n<=60')

# ---------- 3. explicit A_p, B_p ----------
def franel(k): return sum(comb(k, i) ** 3 for i in range(k + 1))
FAM = {
    '(17,6,72)': (8, lambda k: (-1) ** k * franel(k)),
    'Leg32': (16, lambda k: (-1) ** k * comb(2 * k, k) ** 2),
    'Leg54': (27, lambda k: (-1) ** k * factorial(3 * k) // factorial(k) ** 3),
    'L9': (3, lambda k: 0 if k % 3 else (-1) ** (k // 3) * factorial(k) // factorial(k // 3) ** 3),
}
def primes(a, b): return [p for p in range(a, b) if all(p % d for d in range(2, int(p ** .5) + 1))]
def inv(x, p): return pow(x % p, -1, p)
def Hmod(r, p): return sum(inv(i, p) for i in range(1, r + 1)) % p

def data_AB(lam, G, u, p):
    d = u[p] - u[1]; assert d % (p * p) == 0
    beta = (d // p ** 2) % p
    E = {}
    for m in (2, 3, 4, 5):
        x = (u[m * p] - u[m] - m * d * u[m - 1]) % p ** 3; assert x % (p * p) == 0
        E[m] = (x // p ** 2) * inv(m * (m - 1), p) % p
    for m1, m2 in ((2, 3), (2, 4), (3, 4), (2, 5)):
        a11, a12, a21, a22 = u[m1 - 1] % p, u[m1 - 2] % p, u[m2 - 1] % p, u[m2 - 2] % p
        det = (a11 * a22 - a12 * a21) % p
        if det: break
    A = (E[m1] * a22 - a12 * E[m2]) * inv(det, p) % p
    B = (a11 * E[m2] - a21 * E[m1]) * inv(det, p) % p
    assert all((A * u[m - 1] + B * u[m - 2] - E[m]) % p == 0 for m in (2, 3, 4, 5))
    return A, B, beta

def phipsi(G, p, r):
    # (G1): (g_{jp+r} - g_j g_r)/p = j g_j phi_r + j g_{j-1} psi_r  (mod p), j = 1..4
    rows = []
    for j in (1, 2, 3, 4):
        x = G[j * p + r] - G[j] * G[r]; assert x % p == 0
        rows.append((j * G[j] % p, j * G[j - 1] % p, (x // p) % p))
    for i in range(4):
        for k in range(i + 1, 4):
            (a, b, x), (c, d, y) = rows[i], rows[k]
            det = (a * d - b * c) % p
            if det:
                ph = (x * d - b * y) * inv(det, p) % p; ps = (a * y - c * x) * inv(det, p) % p
                assert all((a_ * ph + b_ * ps - x_) % p == 0 for a_, b_, x_ in rows)
                return ph, ps
    raise ValueError

def explicit_AB(lam, G, p):
    q = ((pow(lam, p - 1, p * p) - 1) // p) % p
    A = B = 0
    for r in range(1, p):
        K = comb(p - 1, r - 1) * pow(lam, p - r, p) * inv(r, p) % p
        ph, ps = phipsi(G, p, r)
        g = G[r] % p
        A += K * (ph - g * inv(r, p) - Hmod(r - 1, p) * g)
        B += K * (ps - lam * ph + lam * g * inv(r, p) + lam * q * g)
    B += lam * lam * q * q * inv(2, p)
    return A % p, B % p

for name, (lam, g) in FAM.items():
    for p in primes(7, 40):
        G = [g(k) for k in range(5 * p + 1)]
        u = [sum(comb(n, k) * lam ** (n - k) * G[k] for k in range(n + 1)) for n in range(5 * p + 1)]
        A, B, beta = data_AB(lam, G, u, p)
        assert explicit_AB(lam, G, p) == (A, B), (name, p)
        assert A == beta and B == 0, (name, p)
print('3. explicit A_p, B_p = data, and A_p=beta_p, B_p=0: OK, four families, 7<=p<40')

# ---------- 4. Leg32 congruences used in the proof ----------
for p in primes(5, PMAX):
    N = (p - 1) // 2
    q2 = ((pow(2, p - 1, p * p) - 1) // p) % p
    q16m = (pow(16, p - 1, p ** 3) - 1) // p % (p * p)
    # Lehmer: H_N = -2 q_2 + p q_2^2 mod p^2  (q_2 taken mod p^2)
    q2m = ((pow(2, p - 1, p ** 3) - 1) // p) % (p * p)
    HN = sum(Fr(1, i) for i in range(1, N + 1))
    assert (HN + 2 * q2m - p * q2m * q2m).numerator % (p * p) == 0
    assert (q16m - 4 * q2m - 6 * p * q2m * q2m) % (p * p) == 0
    # C(2r,r)^2/16^r = t(N,r) mod p^2 for r<=N, = 0 mod p^2 for N<r<p
    for r in range(1, p):
        x = Fr(comb(2 * r, r) ** 2, 16 ** r) - (t(N, r) if r <= N else 0)
        assert x.numerator % (p * p) == 0
    # beta_p = -128 q_2^2 + 16 sum t H_{r-1}/r  (mod p)
    lam = 16
    u = lambda n: sum(comb(n, k) * lam ** (n - k) * (-1) ** k * comb(2 * k, k) ** 2 for k in range(n + 1))
    d = u(p) - u(1); assert d % (p * p) == 0
    beta = Fr(d, p * p)
    s = sum(t(N, r) * H(r - 1) / r for r in range(1, N + 1))
    s = Fr(s)
    x = beta - (-128 * q2 * q2 + 16 * s)
    assert x.numerator % p == 0
print('4. Leg32 congruences (Lehmer, q_16, t_r, beta_p): OK for 7<=p<%d' % PMAX)

# ---------- 5. Leg54 ----------
a = sp.symbols('a')
def Tpoly(r):
    return sp.expand(sp.Mul(*[(i - a) * (1 + a + i) for i in range(r)]) / sp.factorial(r) ** 2)
for r in range(1, 11):
    lhs = sp.expand(sum(sp.cancel(Tpoly(r) / (i - a)) + sp.cancel(Tpoly(r) / (1 + a + i)) for i in range(r)))
    rhs = sp.expand(sum(Tpoly(k) / (r - k) for k in range(r)))
    assert lhs == rhs, r
print('5a. Lemma (Euler): OK for r<=10')

def xi_poly_zero(p):
    # Xi(u) = sum_r (1/r) T_r [sum_{i<r} (2i+1)/(i(i+1)-u) - 2H_r], T_r = prod_{i<r}(i(i+1)-u)/r!^2,
    # computed mod p as a polynomial in u = a(1+a); returns True if it is 0 in F_p[u].
    def mul_lin(P, c):  # P(u)*(c-u)
        out = [0] * (len(P) + 1)
        for k, x in enumerate(P):
            out[k] = (out[k] + c * x) % p; out[k + 1] = (out[k + 1] - x) % p
        return out
    tot = [0] * p
    for r in range(1, p):
        roots = [i * (i + 1) % p for i in range(r)]
        c = inv(factorial(r) ** 2, p)
        full = [1]
        for x in roots: full = mul_lin(full, x)
        acc = [(-2 * Hmod(r, p) * y) % p for y in full]
        for i in range(r):
            P = [1]
            for k, x in enumerate(roots):
                if k != i: P = mul_lin(P, x)
            for k, y in enumerate(P): acc[k] = (acc[k] + (2 * i + 1) * y) % p
        for k, y in enumerate(acc): tot[k] = (tot[k] + y * c * inv(r, p)) % p
    return all(x == 0 for x in tot)
for p in primes(5, 60):
    assert xi_poly_zero(p), p
print('5b. Xi(a) = 0 in F_p[a]: OK for 5<=p<60')

def D3(r): return H(3 * r) - H(r)
for p in primes(5, PMAX):
    M = (p - 1) // 3; L = p - 1 - M
    q3 = Fr((3 ** (p - 1) - 1) // p); q27 = Fr((27 ** (p - 1) - 1) // p)
    HM, HM2, HL = H(M), H(M, 2), H(L)
    def zero(x, k): return Fr(x).numerator % p ** k == 0
    assert zero(HL - HM - p * HM2, 2)
    assert zero(HM + Fr(3, 2) * q3, 1)
    eps = 1 if p % 3 == 1 else -1
    Bp = sum(comb(p - 2, k) * (Fr(-1, 2) if k == 1 else Fr(int(sp.bernoulli(k).p), int(sp.bernoulli(k).q)))
             * Fr(1, 3) ** (p - 2 - k) for k in range(p - 1))          # B_{p-2}(1/3), B_1 = -1/2
    assert zero(HM + Fr(3, 2) * q3 - Fr(3, 4) * p * q3 ** 2 + eps * Fr(p, 6) * Bp, 2)   # Lehmer
    assert zero(HM2 - eps * Bp / 2, 1)                                                     # Z.-H. Sun
    assert zero(3 * HM + p * HM2 + Fr(9, 2) * q3 - Fr(9, 4) * p * q3 ** 2, 2)
    assert zero(q27 - 3 * q3 - 3 * p * q3 ** 2, 2)
    v = [Fr(factorial(3 * r), 27 ** r * factorial(r) ** 3) for r in range(p)]
    for r in range(1, p):
        assert zero(v[r] - (t(M, r) if r <= M else 0), 1)
    assert zero(sum(v[r] / r for r in range(1, p)) + Fr(2, 3) * (2 * HM + HL), 2)
    X = sum(v[r] * D3(r) / r for r in range(1, p))
    assert zero(X, 1), p
    lam = 27
    u = lambda n: sum(comb(n, k) * lam ** (n - k) * (-1) ** k * (factorial(3 * k) // factorial(k) ** 3)
                      for k in range(n + 1))
    d = u(p) - u(1); assert d % (p * p) == 0
    s = sum(t(M, r) * H(r - 1) / r for r in range(1, M + 1))
    assert zero(Fr(d, p * p) - (-Fr(243, 2) * q3 ** 2 + 27 * s), 1)
print('5c. Leg54 congruences (H_L, Lehmer, Z.-H. Sun, their combination, q_27, v_r, sum v_r/r, X, beta_p): OK for 5<=p<%d' % PMAX)

# phi_r = 3 g_r (H_3r - H_r) mod p in (G1) for Leg54
lam, g = FAM['Leg54']
for p in primes(7, 40):
    G = [g(k) for k in range(5 * p + 1)]
    for r in range(1, p):
        ph, ps = phipsi(G, p, r)
        assert ps == 0 and (Fr(3 * G[r]) * D3(r) - ph).numerator % p == 0, (p, r)
print('5d. Leg54 (G1): psi_r=0, phi_r = 3 g_r (H_3r-H_r) mod p: OK for 7<=p<40')
