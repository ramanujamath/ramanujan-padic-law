# Archimedean twin of (H_z) for Leg54 at z = 1/8748 (series 17+160n).
# r_n(w): first solution (r_0=1, r_{-1}=0), rho_n(w): companion (rho_0=0, rho_1=1) of
#   (n+w)^3 x_n = P(n+w) x_{n-1} - Q(n+w) x_{n-2},  P(n)=2(2n-1)(54n^2-54n+21), Q(n)=4*729(n-1)(2n-1)(2n-3);
# shat_n(w) = (1+2w)/(1+w)^3 rho_n(w),  kappa(w) = lim shat_n/r_n (extrapolated in powers of n^{-1/3}),
# f(w) = sum_n (17+160(n+w)) (shat_n(w) - kappa(w) r_n(w)) z^n.
# Found (PSLQ):  kappa(0) = L(2,chi_{-3})/4 - pi^2/81,
#   f(0)  = -(6/5)(log2 + 2 log3) + (2/5) pi sqrt3,
#   f'(0) = (18/5) Li2(-2) - (6/5)(log^2 2 + log2 log3 + log^2 3) - (3/5) pi^2 + (2/5) pi sqrt3 log 12.
from mpmath import mp, mpf, matrix, lu_solve, pslq, pi, sqrt, log, polylog, nsum, inf
mp.dps = 90
def full(w, N, deg, Nsum=70):
    a0, b, c = 54, 21, 729; A, B = 17, 160; z = mpf(1)/8748
    P = lambda n: 2*(2*n-1)*(a0*n*n-a0*n+b); Q = lambda n: 4*c*(n-1)*(2*n-1)*(2*n-3)
    ns = sorted({N-i*(N//(2*deg+4)) for i in range(deg+1)}); nset = set(ns)
    pref = (1+2*w)/(1+w)**3
    rp, rc = mpf(0), mpf(1); sp, sc = mpf(0), mpf(1)
    R = [mpf(1)]; S = [mpf(0), pref]; obs = {}
    for k in range(1, N+1):
        n = k+w
        rp, rc = rc, (P(n)*rc-Q(n)*rp)/n**3
        if k >= 2: sp, sc = sc, (P(n)*sc-Q(n)*sp)/n**3
        if k <= Nsum: R.append(rc)
        if 2 <= k <= Nsum: S.append(pref*sc)
        if k in nset: obs[k] = pref*sc/rc
    Am = matrix([[(mpf(N)/n)**(mpf(j)/3) for j in range(deg+1)] for n in ns])
    kap = lu_solve(Am, matrix([obs[n] for n in ns]))[0]
    return sum((A+B*(n+w))*(S[n]-kap*R[n])*z**n for n in range(Nsum+1)), kap
def deriv(N, deg, d):
    return (full(d, N, deg)[0]-full(-d, N, deg)[0])/(2*d)
if __name__ == '__main__':
    f0, k0 = full(mpf(0), 80000, 36); _, k1 = full(mpf(0), 60000, 30)
    d = mpf(10)**-10
    fd = (4*deriv(80000, 36, d)-deriv(80000, 36, 2*d))/3
    fd2 = (4*deriv(60000, 30, d)-deriv(60000, 30, 2*d))/3
    print('kappa(0) digits:', -int(mp.log10(abs(k0-k1))), "  f'(0) digits:", -int(mp.log10(abs(fd-fd2))))
    mp.dps = 28
    L3 = nsum(lambda k: 1/(3*k+1)**2-1/(3*k+2)**2, [0, inf]); l2, l3, s3 = log(2), log(3), sqrt(3)
    print('kappa(0):', pslq([k0, L3, pi**2], maxcoeff=10**5, maxsteps=10**6))
    print('f(0):    ', pslq([f0, l2, l3, pi*s3], maxcoeff=10**5, maxsteps=10**6))
    print("f'(0):   ", pslq([fd, polylog(2, -2), l2**2, l2*l3, l3**2, pi**2, pi*s3*l2, pi*s3*l3, pi*s3], maxcoeff=2000, maxsteps=10**6))
