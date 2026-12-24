"""First-order test at L8 1/64 (rem:L8T1charsum): checks, at primes 13<=p<PMAX,
 (a) T_1 == (3/p) S_p,  S_p = sum_{n<=h} (-1/12)^n C(h,n) (4n+1) phi_n  (mod p), and S_p == -(3/p) q_p(2)/2;
 (b) S_p == (-1)^{h+1} sum_{s in F_p} ((s(1-s))/p) Psi(s/12), Psi(x) = sum_{n<p-1} (4n+1) phi_n x^n;
 (c) the iterated-integral form: phi_n = coefficients of G0 * Lambda, theta[(1-16x^2) G0^2 theta Lambda] = x G0/(1+4x),
     G0 = sum binom(2s,s)^2 x^{2s} (exact over Q, n < 40).
"""
import sys
from fractions import Fraction as Fr
from math import comb
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 300
def primes(a, b): return [n for n in range(a, b) if all(n % d for d in range(2, int(n**.5)+1))]
def leg(a, P): a %= P; return 0 if a == 0 else (1 if pow(a, (P-1)//2, P) == 1 else -1)
def q(l, P): return ((pow(l, P-1, P*P)-1)//P) % P
def T1_direct(P):
    z = pow(64, -1, P)
    def Pc(n): return 2*(2*n-1)*(12*n*n-12*n+4)
    def Qc(n): return 128*(n-1)*(2*n-3)*(2*n-1)
    s = [0, 1]
    for k in range(2, P): s.append((Pc(k)*s[-1]-Qc(k)*s[-2])*pow(k**3, -1, P) % P)
    return sum((1+6*k)*pow(z, k, P)*s[k] for k in range(P)) % P
bad = []
for P in primes(13, PMAX):
    h = (P-1)//2; inv = lambda x: pow(x % P, -1, P)
    phi = {-1: 0, 0: 0}
    for n in range(1, P): phi[n] = (16*(n-1)**2*phi[n-2]+pow(-4, n-1, P))*inv(n*n) % P
    S = sum(pow(inv(-12), n, P)*comb(h, n)*(4*n+1)*phi[n] for n in range(1, h+1)) % P
    ok_a = (T1_direct(P) - leg(3, P)*S) % P == 0 and (S + leg(3, P)*q(2, P)*inv(2)) % P == 0
    u = inv(12)
    cs = sum(leg(s*(1-s), P)*sum((4*n+1)*phi[n]*pow(u*s, n, P) for n in range(1, P-1)) for s in range(P)) % P
    ok_b = (S - (-1)**(h+1)*cs) % P == 0
    if not (ok_a and ok_b): bad.append((P, ok_a, ok_b))
print("(a),(b) failures at 13<=p<%d:" % PMAX, bad)
# (c) over Q
N = 40
G0 = [Fr(comb(2*(n//2), n//2)**2) if n % 2 == 0 else Fr(0) for n in range(N)]
phiQ = {-1: Fr(0), 0: Fr(0)}
for n in range(1, N): phiQ[n] = (16*(n-1)**2*phiQ[n-2]+(-4)**(n-1))/Fr(n*n)
def mul(a, b): return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(N)]
inner = mul(G0, [Fr((-4)**k) for k in range(N)])          # G0/(1+4x)
xin = [Fr(0)]+inner[:N-1]                                     # x G0/(1+4x)
I1 = [xin[k]/k if k else Fr(0) for k in range(N)]             # theta^{-1}
den = mul([Fr(1), Fr(0), Fr(-16)]+[Fr(0)]*(N-3), mul(G0, G0))
# divide I1 by den
inv_den = [Fr(0)]*N; inv_den[0] = 1/den[0]
for k in range(1, N): inv_den[k] = -sum(den[i]*inv_den[k-i] for i in range(1, k+1))/den[0]
thL = mul(I1, inv_den)
Lam = [thL[k]/k if k else Fr(0) for k in range(N)]
Phi = mul(G0, Lam)
print("(c) Phi = G0*Lambda matches phi_n for n<40:", all(Phi[n] == phiQ[n] for n in range(1, N)))
# (d) general series: T_1 == (1/2)(1-y)^{h-1} (-1)^{h+1} sum_s ((s(1-s))/p) Psi_z(u s),
#     Psi_z(x) = sum_{n<p-1} (A(1-y) + B(n + y/2)) phi_n x^n,  y = 16 z, u = y/(4(1-y))
def T1_gen(A, B, z, P):
    def Pc(n): return 2*(2*n-1)*(12*n*n-12*n+4)
    def Qc(n): return 128*(n-1)*(2*n-3)*(2*n-1)
    zz = z.numerator*pow(z.denominator, -1, P) % P
    s = [0, 1]
    for k in range(2, P): s.append((Pc(k)*s[-1]-Qc(k)*s[-2])*pow(k**3, -1, P) % P)
    return sum((A+B*k)*pow(zz, k, P)*s[k] for k in range(P)) % P
bad = []
for A, B, z in [(1, 6, Fr(1, 64)), (7, 30, Fr(-1, 128)), (11, 70, Fr(-1, 768)), (61, 462, Fr(1, 1600)), (2081, 24882, Fr(-1, 156800))]:
    for P in primes(13, 200):
        if any(f % P == 0 for f in (105, A, B, z.numerator, z.denominator)): continue
        y = 16*z.numerator*pow(z.denominator, -1, P) % P
        if (1-y) % P == 0: continue
        h = (P-1)//2; inv = lambda x: pow(x % P, -1, P)
        phi = {-1: 0, 0: 0}
        for n in range(1, P): phi[n] = (16*(n-1)**2*phi[n-2]+pow(-4, n-1, P))*inv(n*n) % P
        u = y*inv(4*(1-y)) % P
        cs = sum(leg(s*(1-s), P)*sum((A*(1-y)+B*(n+y*inv(2)))*phi[n]*pow(u*s, n, P) for n in range(1, P-1)) for s in range(P)) % P
        val = inv(2)*pow(1-y, h-1, P)*(-1)**(h+1)*cs % P
        if (val - T1_gen(A, B, z, P)) % P: bad.append((str(z), P))
print("(d) general character-sum formula, five series, 13<=p<200, failures:", bad)
