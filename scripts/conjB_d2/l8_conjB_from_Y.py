"""d_2 / Conjecture B for the five rational L8 series.

Checks, at primes 11 <= p < PMAX:
 (a) exact identity d_2 = -2c p^2 binom(2p,p) u_{p-1} z^p g(p), g(w) = f(w)/(1-2w)  (small p, exact rationals);
 (b) Yhat := Y + 2 T_1 == Q_z + (c_z+B)/8 chi E_{p-3}  (mod p)  [= Y law of obs:L8Yfive];
 (c) the explicit p^4 law
     S_p == chi p A + chi p^2 X^lam + p^3 [ c_z L + chi((5 q_2 + q_p(z)) X_p + 4cz Q_z) ]  (mod p^4),
     L = E_{p-3}/2, directly from S_p.
Usage: python3 l8_conjB_from_Y.py [PMAX]
"""
import sys
from fractions import Fraction as Fr
from sympy import primerange

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 600
a_, b_, c_ = 12, 4, 32          # L8 = C-family (a,b,c)

def Pc(n): return 2*(2*n-1)*(a_*n*n-a_*n+b_)
def Qc(n): return 4*c_*(n-1)*(2*n-3)*(2*n-1)

# Euler numbers E_n (exact) by Seidel's algorithm for E_{p-3}
def euler_numbers(N):
    # zigzag numbers A_n, E_{2m} = (-1)^m A_{2m}
    row = [1]; A = [1]
    for n in range(1, N+1):
        new = [0]
        for x in reversed(row):
            new.append(new[-1] + x)
        row = new; A.append(row[-1])
    return [((-1)**(n//2))*A[n] if n % 2 == 0 else 0 for n in range(N+1)]
EUL = euler_numbers(PMAX)

def q(l, p, M):  # Fermat quotient mod p^M (rational l = num/den)
    l = Fr(l); n, d = abs(l.numerator), l.denominator
    mod = p**(M+1)
    v = (pow(n, p-1, mod) - pow(d, p-1, mod) * 1) % mod
    v = v * pow(pow(d, p-1, mod), -1, mod) % mod
    return (v // p) % p**M

def lam(l, p):  # (1/p) log_p(l^{p-1}) mod p^2 = q - p q^2/2
    qt = q(l, p, 2); return (qt - p * qt * qt * pow(2, -1, p*p)) % (p*p)

def dilog(t, p):  # sum_{k<p} t^k / k^2 mod p
    t = Fr(t); tm = t.numerator * pow(t.denominator, -1, p) % p
    return sum(pow(tm, k, p) * pow(k*k, -1, p) for k in range(1, p)) % p

def Lam(t, p):
    t = Fr(t); qt = (q(abs(t.numerator), p, 1) - q(t.denominator, p, 1)) % p
    tm = t.numerator * pow(t.denominator, -1, p) % p
    return (dilog(t, p) + tm * qt * qt * pow(2, -1, p)) * pow((1 - tm) % p, -1, p) % p

S = lambda *x: x
# series: A, B, z, X as dict {ell: coeff}, c_z, Q_z(p) function
def Q64(p):  q2 = q(2,p,1); return -Fr(1,4)*q2*q2
def Q128(p): q2 = q(2,p,1); return -2*q2*q2
def Q768(p):
    q2, q3 = q(2,p,1), q(3,p,1); return 9*q2*q2+6*q2*q3-3*q3*q3+24*Lam(-2,p)
def Q1600(p):
    q2, q5 = q(2,p,1), q(5,p,1); return Fr(75,4)*q2*q2+75*q2*q5-25*q5*q5+50*Lam(-4,p)
def Q156800(p):
    q2, q5, q7 = q(2,p,1), q(5,p,1), q(7,p,1)
    return (-Fr(2450,3)*q2*q2-14700*q2*q5-Fr(24500,3)*q2*q7+2450*q5*q5+4900*q5*q7
            -Fr(2450,3)*q7*q7-9800*Lam(-4,p)+Fr(19600,3)*Lam(Fr(-5,2),p))
SERIES = [
    ("1/64",      1,     6,     Fr(1,64),      {2: -1},                          Fr(-6),    Q64),
    ("-1/128",    7,     30,    Fr(-1,128),    {2: 2},                           Fr(14),    Q128),
    ("-1/768",    11,    70,    Fr(-1,768),    {2: -1, 3: 1},                    Fr(34,3),  Q768),
    ("1/1600",    61,    462,   Fr(1,1600),    {2: 3, 5: -2},                    Fr(-46),   Q1600),
    ("-1/156800", 2081,  24882, Fr(-1,156800), {2: Fr(10,3), 5: -2, 7: Fr(2,3)}, Fr(66),    Q156800),
]

def md(x, m):  # rational -> Z/m
    x = Fr(x); return x.numerator * pow(x.denominator, -1, m) % m

def check_prime(name, A, B, z, Xd, cz, Qf, p):
    chi = 1 if p % 4 == 1 else -1
    m4 = p**4
    zz = md(z, m4)
    # S_p mod p^4
    u = [1, 4]; 
    for n in range(2, p):
        u.append(md(Fr((12*n*n-12*n+4)*u[-1] - 32*(n-1)**2*u[-2], n*n), m4))
    Sp = 0; cb = 1; zp = 1
    for n in range(p):
        if n > 0: cb = cb * 2*(2*n-1) * pow(n, -1, m4) % m4
        Sp = (Sp + (A+B*n) * cb * u[n] * zp) % m4
        zp = zp * zz % m4
    # T1 mod p^2, Y mod p via dual numbers (value mod p^2, derivative mod p)
    m2 = p*p
    def dmul(x, y, m): return ((x[0]*y[0]) % m, (x[0]*y[1] + x[1]*y[0]) % m)
    def dinv(x, m): i = pow(x[0], -1, m); return (i, (-x[1]*i*i) % m)
    def poly(c0, c1, m): return (c0 % m, c1 % m)
    sig_prev = (0, 0)
    # sigma_1 = (1-4w^2)/(1+w)^3 -> (1, -3) to first order
    sig = (1, (-3) % m2)
    T1 = 0; Yd = 0; z2 = md(z, m2)
    zk = z2
    # k = 1 term
    T1 = (T1 + (A+B) * zk * sig[0]) % m2
    Yd = (Yd + (A+B) * zk * sig[1] + B * zk * sig[0]) % m2
    for k in range(2, p):
        n0 = k
        # derivatives of Pc, Qc at n0 exactly
        dP = 2*2*(a_*n0*n0-a_*n0+b_) + 2*(2*n0-1)*(2*a_*n0-a_)
        dQ = 4*c_*((2*n0-3)*(2*n0-1) + (n0-1)*2*(2*n0-1) + (n0-1)*(2*n0-3)*2)
        Pn = (Pc(n0) % m2, dP % m2); Qn = (Qc(n0) % m2, dQ % m2)
        den = (pow(n0, 3, m2), 3*n0*n0 % m2)
        num = dmul(Pn, sig, m2); t2 = dmul(Qn, sig_prev, m2)
        num = ((num[0]-t2[0]) % m2, (num[1]-t2[1]) % m2)
        new = dmul(num, dinv(den, m2), m2)
        sig_prev, sig = sig, new
        zk = zk * z2 % m2
        T1 = (T1 + (A+B*k) * zk * sig[0]) % m2
        Yd = (Yd + (A+B*k) * zk * sig[1] + B * zk * sig[0]) % m2
    Yhat = (Yd + 2*T1) % p
    E = EUL[p-3] % p
    # T1 law check (thm:L8T1law): T1 == X^lam/(4cz) + kappa_z chi p E
    Xlam = sum(md(cf, m2) * lam(l, p) for l, cf in Xd.items()) % m2
    Xq = sum(md(cf, p) * q(l, p, 1) for l, cf in Xd.items()) % p
    kap = (cz + 2*A) / 16
    T1law = (Xlam * md(1/(4*c_*z), m2) + md(kap, m2) * chi * p * E) % m2
    ok_T1 = (T1 - T1law) % m2 == 0
    Qz = md(Qf(p), p)
    ok_Y = (Yhat - Qz - md((cz+B)/8, p)*chi*E) % p == 0
    # explicit p^4 law
    Lval = md(Fr(EUL[p-3], 2), p)
    qz = (q(abs(z.numerator), p, 1) - q(z.denominator, p, 1)) % p
    Xlam4 = sum(md(cf, p**2) * lam(l, p) for l, cf in Xd.items()) % (p*p)
    rhs = (chi*p*A + chi*p*p*Xlam4 + p**3 * ((md(cz, p)*Lval + chi*((5*q(2,p,1)+qz)*Xq + md(4*c_*z, p)*Qz)) % p)) % m4
    ok_S = (Sp - rhs) % m4 == 0
    return ok_T1, ok_Y, ok_S

def exact_identity(A, B, z, p):
    c = c_
    v = [Fr(1)]; u = [Fr(1), Fr(4)]
    for n in range(2, 2*p): u.append(Fr((12*n*n-12*n+4)*u[-1] - 32*(n-1)**2*u[-2], n*n))
    from math import comb
    v = [comb(2*n, n)*u[n] for n in range(2*p)]
    def run(w, y_m1, y_0):
        ys = [y_m1, y_0]
        for k in range(1, p):
            nn = k + w
            ys.append((Pc(nn)*ys[-1] - Qc(nn)*ys[-2]) / Fr(nn)**3)
        return ys[1:]   # y_0..y_{p-1}
    r = run(Fr(p), Fr(0), Fr(1)); vs = run(Fr(p), Fr(1), Fr(0))
    # shifting identity
    assert all(v[p+k] == v[p]*r[k] + v[p-1]*vs[k] for k in range(p))
    d2 = v[p-1]*z**p*sum((A+B*(p+k))*vs[k]*z**k for k in range(p))
    sigma = [vk/(4*c*Fr(p)) for vk in vs]   # varsigma_k = w psi_k, sigma_k = psi_k/(4c)
    g = sum((A+B*(p+k))*z**k*sigma[k] for k in range(p)) / (1-2*p)
    rhs1 = -2*c*p*p*comb(2*p, p)*u[p-1]*z**p*g
    return d2 == rhs1

if __name__ == "__main__":
    for name, A, B, z, Xd, cz, Qf in SERIES:
        print(name, "exact d2 identity at p=11,13:",
              [exact_identity(A, B, z, p) for p in (11, 13)])
    for name, A, B, z, Xd, cz, Qf in SERIES:
        bad = []; n = 0
        for p in primerange(11, PMAX):
            if any(f % p == 0 for f in (3*5*7, A, B, z.numerator, z.denominator)): continue
            r = check_prime(name, A, B, z, Xd, cz, Qf, p); n += 1
            if not all(r): bad.append((p, r))
        print(f"{name}: {n} primes, failures (p,(T1 law, Yhat law, p^4 law)): {bad}")
