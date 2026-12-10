"""The constant L(h,3) of the level-one regulator, h = E6/E4^{1/2}, as a conifold value.

Reduction (notes, Section 8).  On the imaginary axis tau = iy, h dq/q = F0 dt/t and y^2 F0 = Y2/(2 pi^2) (Clausen),
so the regularized Mellin value is
    L(h,3) = A_2 - 2 pi^2 A_0,    A_k = [v^k] P(v),   P(v) = T(v)/C(v),
    T(v) = sum_{n>=0} C(n+v) 1728^{-(n+v)} / (n+v),   C(x) = Gamma(1+6x)/(Gamma(1+3x) Gamma(1+x)^3),
the sum being the primitive  int Y(v) dt/t  of the deformed Frobenius solution at the conifold t = 1/1728 (z = 1).
Since log C(v) = 12 zeta(2) v^2 - 62 zeta(3) v^3 + ... and 12 zeta(2) = 2 pi^2, writing T = sum tau_k v^k (tau_{-1} = 1):
    L(h,3) = 62 zeta(3) + (tau_2 - 4 pi^2 tau_0).
This script computes the tau_k (term-by-term Taylor expansion in v with polygamma functions, partial sums to
N = 96000 with the tail extrapolated in N^{-3/2-i}), and prints tau_2 - 4 pi^2 tau_0 and L(h,3)/zeta(3).
Usage: python3 level1_conifold.py [K] [dps]
"""
import sys
import mpmath as mp

K = int(sys.argv[1]) if len(sys.argv) > 1 else 5
mp.mp.dps = int(sys.argv[2]) if len(sys.argv) > 2 else 40
PARTS = [(6, 1), (3, -1), (1, -3)]          # C(x) = prod Gamma(1 + k x)^nu
LN = mp.log(1728)


def ser_exp(c, K):
    e = [mp.mpf(0)]*(K + 1); e[0] = mp.exp(c[0])
    for n in range(1, K + 1):
        e[n] = mp.fsum(k*c[k]*e[n - k] for k in range(1, n + 1))/n
    return e


def term_series(n, K):
    """Taylor coefficients in v of C(n+v) 1728^{-(n+v)}/(n+v), n >= 1."""
    c = [mp.mpf(0)]*(K + 1)
    c[0] = sum(nu*mp.loggamma(1 + k*n) for k, nu in PARTS) - n*LN - mp.log(n)
    for j in range(1, K + 1):
        c[j] = sum(nu*k**j*mp.polygamma(j - 1, 1 + k*n) for k, nu in PARTS)/mp.factorial(j) + (-1)**j/(j*mp.mpf(n)**j)
    c[1] -= LN
    return ser_exp(c, K)


def extrap(vals, Ns):
    m = len(Ns)
    A = mp.matrix([[1] + [mp.mpf(N)**(-mp.mpf(3)/2 - i) for i in range(m - 1)] for N in Ns])
    return mp.lu_solve(A, mp.matrix(vals))[0]


def taus(K):
    Ns = [1500*2**i for i in range(7)]
    S = [mp.mpf(0)]*(K + 1); sums = {}; n = 1
    for N in Ns:
        while n <= N:
            ts = term_series(n, K)
            for k in range(K + 1): S[k] += ts[k]
            n += 1
        sums[N] = list(S)
    Tn = [extrap([sums[N][k] for N in Ns], Ns) for k in range(K + 1)]
    c0 = [mp.mpf(0)]*(K + 2)                 # log C(v) - v log 1728
    for j in range(2, K + 2):
        c0[j] = sum(nu*mp.zeta(j)*(-k)**j for k, nu in PARTS)/j
    c0[1] = -LN
    e0 = ser_exp(c0, K + 1)                  # n = 0 term: C(v) 1728^{-v} / v
    tau = {-1: e0[0]}
    for k in range(K):
        tau[k] = Tn[k] + e0[k + 1]
    return tau


def check_inputs(M=25):
    """Exact power-series checks of the two classical inputs of the reduction:
    (a) Clausen: F1^2 = 2 F0 F2, i.e. Y1^2 = 2 F0 Y2, where F_i = [v^i] sum_n r_n(v) t^n, r_n(v) = C(n+v)/C(v);
    (b) mirror map: q = t exp(F1/F0) inverts t = 1/j(q)."""
    from fractions import Fraction as Fr
    from math import factorial
    def Cn(n): return Fr(factorial(6*n), factorial(3*n)*factorial(n)**3)
    F = [[Fr(0)]*M for _ in range(3)]
    for n in range(M):
        H1 = sum(nu*k*sum(Fr(1, j) for j in range(1, k*n + 1)) for k, nu in PARTS)
        H2 = -sum(nu*k*k*sum(Fr(1, j*j) for j in range(1, k*n + 1)) for k, nu in PARTS)
        F[0][n] = Cn(n); F[1][n] = Cn(n)*H1; F[2][n] = Cn(n)*(H1*H1 + H2)/2
    mul = lambda a, b: [sum(a[i]*b[k - i] for i in range(k + 1)) for k in range(M)]
    okA = mul(F[1], F[1]) == [2*x for x in mul(F[0], F[2])]
    # (b): j(q) from E4^3/Delta; t(q) = 1/j = q*u(q); then check log(q/t) == F1/F0 evaluated at t(q)
    def sig(k, n): return sum(d**k for d in range(1, n + 1) if n % d == 0)
    E4 = [Fr(1)] + [Fr(240*sig(3, n)) for n in range(1, M)]
    P = [Fr(1)] + [Fr(0)]*(M - 1)                      # prod (1-q^n)^24
    for n in range(1, M):
        for _ in range(24):
            P = [P[k] - (P[k - n] if k >= n else 0) for k in range(M)]
    E43 = mul(mul(E4, E4), E4)
    def inv(a):
        g = [Fr(0)]*M; g[0] = 1/a[0]
        for k in range(1, M): g[k] = -sum(a[i]*g[k - i] for i in range(1, k + 1))/a[0]
        return g
    u = mul(P, inv(E43))                               # t = q u(q)
    tq = [Fr(0)] + u[:M - 1]
    def compose(a):                                    # a(t(q)) as a q-series
        out = [Fr(0)]*M; tp = [Fr(1)] + [Fr(0)]*(M - 1)
        for n in range(M):
            out = [o + a[n]*x for o, x in zip(out, tp)]; tp = mul(tp, tq)
        return out
    ratio = mul(compose(F[1]), inv(compose(F[0])))     # F1/F0 at t(q)
    # log(q/t) = -log u(q): compare derivatives: q d/dq(-log u) = -q u'/u
    lhs = [k*x for k, x in enumerate(ratio)]
    rhs = [-x for x in mul([k*x for k, x in enumerate(u)], inv(u))]
    okB = lhs == rhs and ratio[0] == 0 and u[0] == 1
    print(f'[{"PASS" if okA else "FAIL"}] Clausen F1^2 = 2 F0 F2 (to t^{M})')
    print(f'[{"PASS" if okB else "FAIL"}] mirror map log q = log t + F1/F0 with t = 1/j (to q^{M})')
    return okA and okB


if __name__ == '__main__':
    check_inputs()
    tau = taus(K)
    for k, v in tau.items():
        print(f'tau_{k:<2d} = {mp.nstr(v, mp.mp.dps - 8)}')
    print('tau_2 - 4 pi^2 tau_0 =', mp.nstr(tau[2] - 4*mp.pi**2*tau[0], 5))
    print('L(h,3)/zeta(3)       =', mp.nstr((tau[2] - 4*mp.pi**2*tau[0] + 62*mp.zeta(3))/mp.zeta(3), mp.mp.dps - 10))
