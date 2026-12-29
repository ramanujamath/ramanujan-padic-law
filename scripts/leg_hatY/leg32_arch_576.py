# Archimedean twin for Leg32 at 1/576 (series 1+8n). The local exponents at x=1/64 coincide, so
# r_n ~ 64^n n^{-1} (a log n + b)(1+O(1/n)); both solutions are fitted in the basis n^{-j}(log n, 1), and
# kappa(w) = ratio of the log-coefficients. Found: kappa(0) = G/4 (Catalan), a = 1/pi^2,
# f(0) = -(9/32) log 3,  f'(0) = -(9/16) Li2(-2) - (9/32) log^2 3 - (9/64) pi^2,
# and f'(0) - image(Q_z) = -(5/32) pi^2 for Q_z = -(1/4)Li2_p(-2) - (1/32)Li2_p(4) - (9/32) q3^2.
from mpmath import mp, mpf, matrix, lu_solve, pslq, pi, log, polylog, catalan
def run32(w, N, deg, Nsum=110):
    a0, b, c = 32, 12, 256; A, B = 1, 8; z = mpf(1)/576
    P = lambda n: 2*(2*n-1)*(a0*n*n-a0*n+b); Q = lambda n: 4*c*(n-1)*(2*n-1)*(2*n-3)
    m = 2*(deg+1); ns = sorted({N-i*(N//(m+4)) for i in range(m)}); nset = set(ns)
    pref = (1+2*w)/(1+w)**3
    rp, rc = mpf(0), mpf(1); sp, sc = mpf(0), mpf(1); R = [mpf(1)]; S = [mpf(0), pref]; ur = {}; us = {}
    for k in range(1, N+1):
        n = k+w
        rp, rc = rc, (P(n)*rc-Q(n)*rp)/n**3
        if k >= 2: sp, sc = sc, (P(n)*sc-Q(n)*sp)/n**3
        if k <= Nsum: R.append(rc)
        if 2 <= k <= Nsum: S.append(pref*sc)
        if k in nset: s = mpf(64)**k/k; ur[k] = rc/s; us[k] = pref*sc/s
    M = matrix([[(mpf(N)/n)**j*(log(n) if t == 0 else 1) for j in range(deg+1) for t in (0, 1)] for n in ns])
    ar = lu_solve(M, matrix([ur[n] for n in ns])); as_ = lu_solve(M, matrix([us[n] for n in ns]))
    kap = as_[0]/ar[0]
    return sum((A+B*(n+w))*(S[n]-kap*R[n])*z**n for n in range(Nsum+1)), kap, ar[0]
if __name__ == '__main__':
    mp.dps = 110
    f0, k0, a0 = run32(mpf(0), 60000, 18); _, k1, _ = run32(mpf(0), 40000, 14)
    D = lambda h: (run32(h, 60000, 18)[0]-run32(-h, 60000, 18)[0])/(2*h)
    d = mpf(10)**-12; fd = (4*D(d)-D(2*d))/3
    print('kappa(0) digits:', -int(mp.log10(abs(k0-k1))))
    mp.dps = 40; l2, l3 = log(2), log(3)
    print('kappa(0) vs Catalan:', pslq([k0, catalan], maxcoeff=100), '  log-coeff vs 1/pi^2:', pslq([a0*pi**2, 1], maxcoeff=100))
    print('f(0):', pslq([f0, l2, l3, pi, pi*l2, catalan], maxcoeff=10**5, maxsteps=10**6))
    print("f'(0):", pslq([fd, polylog(2, -2), l2**2, l2*l3, l3**2, pi**2, pi*l2, pi*l3, pi, catalan], maxcoeff=10**4, maxsteps=10**7))
    Lam = lambda t: polylog(2, t); q4 = 2*l2
    pred = -(3*Lam(-2)+l2**2)/4-((-3)*(-q4**2/2-Lam(mpf(1)/4))-2*q4**2)/32-mpf(9)/32*l3**2
    print("f'(0) - image(Q_z):", pslq([fd-pred, pi**2, pi*l2, pi*l3, pi, catalan], maxcoeff=10**5, maxsteps=10**6))
