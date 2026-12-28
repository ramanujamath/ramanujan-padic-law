"""(e) for (17,6,72), new route (2026-12-28): one-binomial form of the first Franel deformation.
 (1) symbolic: with a(n,k)=(n+k)!2^(n-2k)/((n-2k)!k!^3) and G(n,k)=-24(3n+4)(n+k)!2^(n-2k)/((n-2k+2)!(k-1)!^3),
     (n+2)^2 a(n+2,k)-(7(n+1)(n+2)+2)a(n+1,k)-8(n+1)^2 a(n,k) = G(n,k+1)-G(n,k)  (as rational functions after dividing by a(n,k));
 (2) exact, n<NMAX: rho^6A_n(w) == sum_k a(n,k)(1+(3/2)w(H_{n+k}-H_k)) mod w^2;
 (3) mod p, 5<=p<hi: sum_{n<p} f_n t^n and sum_{n<p} y'_n t^n in the polynomial form of prop:onebinomp (via polylemma-style expansion);
 (4) mod p, 11<=p<hi: R_p from (3) equals R_p from the recurrence, and R_p == (13/8)B - 9 q_p(2)^3 (cor:eR; not proved).
Usage: python3 franel_onebinom.py [hi] [NMAX]"""
import sys
from fractions import Fraction as Fr
from math import factorial
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 150
NMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 60
try:
    import sympy as sp
    n, k = sp.symbols('n k')
    rho1 = 2*(n+k+1)/(n-2*k+1); rho2 = 4*(n+k+1)*(n+k+2)/((n-2*k+1)*(n-2*k+2))
    sig = (n+k+1)*(n-2*k)*(n-2*k-1)/(4*(k+1)**3)
    R = -24*k**3*(3*n+4)/((n-2*k+1)*(n-2*k+2))          # G = R*a
    lhs = (n+2)**2*rho2 - (7*(n+1)*(n+2)+2)*rho1 - 8*(n+1)**2
    print('(1) certificate identity:', sp.simplify(lhs - (R.subs(k, k+1)*sig - R)) == 0)
except ImportError:
    print('(1) skipped (no sympy)')
# (2)
H = [Fr(0)]
for i in range(1, 3*NMAX+5): H.append(H[-1] + Fr(1, i))
y = [(Fr(1), Fr(0))]
def mul(x, z): return (x[0]*z[0], x[0]*z[1] + x[1]*z[0])
for m in range(1, NMAX):
    A = (Fr(m*m), Fr(2*m)); Bc = (Fr(7*m*(m-1)+2), Fr(7*(2*m-1))); C = (Fr(8*(m-1)**2), Fr(16*(m-1)))
    prev2 = y[m-2] if m >= 2 else (Fr(0), Fr(0))
    rhs = (Bc[0]*y[m-1][0] + C[0]*prev2[0], Bc[0]*y[m-1][1] + Bc[1]*y[m-1][0] + C[0]*prev2[1] + C[1]*prev2[0])
    v0 = rhs[0]/A[0]; y.append((v0, (rhs[1] - A[1]*v0)/A[0]))
a = lambda N, K: Fr(factorial(N+K)*2**(N-2*K), factorial(N-2*K)*factorial(K)**3)
ok2 = all(sum(a(N, K) for K in range(N//2+1)) == y[N][0] and
          sum(a(N, K)*Fr(3, 2)*(H[N+K]-H[K]) for K in range(N//2+1)) == y[N][1] for N in range(NMAX))
print('(2) exact deformed identity for n <', NMAX, ':', ok2)
# (3), (4)
def primes(lo, h): return [p for p in range(lo, h) if p > 1 and all(p % d for d in range(2, int(p**.5)+1))]
def pm(a_, b_, p):
    out = [0]*(len(a_)+len(b_)-1)
    for i, x in enumerate(a_):
        if x:
            for j, z in enumerate(b_): out[i+j] = (out[i+j] + x*z) % p
    return out
ok3 = ok4 = True
for p in primes(5, hi):
    I = lambda z: pow(z % p, -1, p)
    f = [1]; y1 = [0]
    for m in range(1, p):
        A0 = m*m; A1 = 2*m; B0 = 7*m*(m-1)+2; B1 = 7*(2*m-1); C0 = 8*(m-1)**2; C1 = 16*(m-1)
        pf, py = f[-1], y1[-1]; ppf, ppy = (f[-2], y1[-2]) if m >= 2 else (0, 0)
        r0 = (B0*pf + C0*ppf) % p; r1 = (B1*pf + B0*py + C1*ppf + C0*ppy) % p
        v0 = r0*I(A0) % p; f.append(v0); y1.append((r1 - A1*v0)*I(A0) % p)
    Hm = [0]*p
    for i in range(1, p): Hm[i] = (Hm[i-1] + I(i)) % p
    fa = [1]
    for i in range(1, p): fa.append(fa[-1]*i % p)
    bi = lambda N, K: fa[N]*I(fa[K]*fa[N-K]) % p
    F = [0]*p; Y = [0]*p
    for kk in range((p-1)//3+1):
        M = p-1-3*kk; ck = fa[3*kk]*I(fa[kk]**3) % p
        pw = [[bi(e, m)*pow(-2, m, p) % p for m in range(e+1)] for e in range(M+1)]
        base = [0]*(2*kk) + [1]
        for t_, x in enumerate(pm(base, pw[M], p)): F[t_] = (F[t_] + ck*x) % p
        Q = [x*(Hm[3*kk]-Hm[kk]) % p for x in pw[M]]
        for i in range(1, M+1):
            for t_, x in enumerate(pm(pw[M-i], [0]*i + [pow(-2, i, p)*I(i) % p], p)): Q[t_] = (Q[t_] - x) % p
        for t_, x in enumerate(pm(base, Q, p)): Y[t_] = (Y[t_] + 3*I(2)*ck*x) % p
    for N in range(p):
        for K in range(N//2+1):
            if N+K >= p: Y[N] = (Y[N] - 3*I(2)*fa[N+K-p]*pow(2, N-2*K, p)*I(fa[N-2*K]*fa[K]**3)) % p
    ok3 &= (F == f and Y == y1)
    if p >= 11:
        Rrec = sum((-1)**j*Hm[j+1]*(y1[j]*I(j+1) - f[j]*I((j+1)**2)) for j in range(p-1)) % p
        Rnew = sum((-1)**j*Hm[j+1]*(Y[j]*I(j+1) - F[j]*I((j+1)**2)) for j in range(p-1)) % p
        B = -sum(pow(i, -3, p) for i in range(1, (p-1)//2+1))*I(2) % p      # H^(3)_{(p-1)/2} == -2B
        q2 = (pow(2, p-1, p*p)-1)//p % p
        ok4 &= (Rrec == Rnew == (13*I(8)*B - 9*q2**3) % p)
print('(3) polynomial forms mod p, 5 <= p <', hi, ':', ok3)
print('(4) R_p from (3) == R_p from recurrence == (13/8)B - 9q_p(2)^3, 11 <= p <', hi, ':', ok4)
