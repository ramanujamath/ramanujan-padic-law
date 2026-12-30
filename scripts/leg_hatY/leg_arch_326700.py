# Archimedean twin of the hat-Y law for the fifth Legendre-type series, Leg54 (1427+18144n, z=1/326700),
# S = {2,3,5,7,11}  (obs:legarchtwins, obs:legYhatfifth(1)).
# Construction as in obs:leg8748arch: r_n(w), rho_n(w) first solution / companion of the Leg54 recurrence with n -> n+w,
#   shat_n(w) = (1+2w)/(1+w)^3 rho_n(w),  kappa(w) = lim shat_n(w)/r_n(w),
#   f(w) = sum_n (A+B(n+w)) (shat_n(w) - kappa(w) r_n(w)) z^n.
# Improvement over leg_arch_twins.py: the w-derivatives are carried exactly through the recurrence (dual numbers at w=0),
# so kappa'(0) is extrapolated directly (powers of n^{-1/3}) instead of by finite differences; kappa(0) is checked against
# its closed form L(2,chi_{-3})/4 - pi^2/81.  The three Leg54 series 1/300, -1/1350, 1/8748 are recomputed as a control.
# Then: PSLQ of f(0) against log l (l in S), pi sqrt3 (twin of the T_1 law, Table row 63);
#       Q_z^inf = image of the fitted Q_z (obs:legYhatfifth(1)) under q_l -> log l, Lambda_p(t) -> Li2(t) (t<1), with
#       Li2_p(t) = (1-t) Lambda_p(t) - (t/2) q_p(t)^2;  PSLQ of f'(0) - Q_z^inf against pi^2, pi sqrt3 log l, pi sqrt3.
# Usage: python3 leg_arch_326700.py            (writes the report to stdout)
import time
from fractions import Fraction as Fr
from mpmath import mp, mpf, matrix, lu_solve, pslq, pi, sqrt, log, polylog, nsum, inf

a0, b, c = 54, 21, 729
def P(n): return 2*(2*n-1)*(a0*n*n-a0*n+b)
def dP(n): return 4*(a0*n*n-a0*n+b)+2*(2*n-1)*(2*a0*n-a0)
def Q(n): return 4*c*(n-1)*(2*n-1)*(2*n-3)
def dQ(n): return 4*c*((2*n-1)*(2*n-3)+2*(n-1)*(2*n-3)+2*(n-1)*(2*n-1))

def run(N, deg, Nsum):
    """values and w-derivatives at w=0 of r_n, shat_n (n <= Nsum) and extrapolated kappa(0), kappa'(0)."""
    ns = sorted({N-i*(N//(2*deg+4)) for i in range(deg+1)}); nset = set(ns)
    rp, drp, rc, drc = mpf(0), mpf(0), mpf(1), mpf(0)      # r_{-1}=0, r_0=1
    sp, dsp, sc, dsc = mpf(0), mpf(0), mpf(1), mpf(0)      # rho_0=0, rho_1=1 (independent of w)
    R, dR = [mpf(1)], [mpf(0)]
    S, dS = [mpf(0), mpf(1)], [mpf(0), mpf(-1)]              # shat = pref*rho, pref(0)=1, pref'(0)=-1
    g, dg = {}, {}
    for k in range(1, N+1):
        n = mpf(k); Pn, dPn, Qn, dQn = P(n), dP(n), Q(n), dQ(n); n3 = n**3; dn3 = 3*n*n
        x = (Pn*rc-Qn*rp)/n3; dx = (dPn*rc+Pn*drc-dQn*rp-Qn*drp-dn3*x)/n3
        rp, drp, rc, drc = rc, drc, x, dx
        if k >= 2:
            y = (Pn*sc-Qn*sp)/n3; dy = (dPn*sc+Pn*dsc-dQn*sp-Qn*dsp-dn3*y)/n3
            sp, dsp, sc, dsc = sc, dsc, y, dy
        sh, dsh = sc, dsc-sc
        if k <= Nsum:
            R.append(rc); dR.append(drc)
            if k >= 2: S.append(sh); dS.append(dsh)
        if k in nset:
            g[k] = sh/rc; dg[k] = (dsh*rc-sh*drc)/rc**2
    Am = matrix([[(mpf(N)/n)**(mpf(j)/3) for j in range(deg+1)] for n in ns])
    k0 = lu_solve(Am, matrix([g[n] for n in ns]))[0]
    k1 = lu_solve(Am, matrix([dg[n] for n in ns]))[0]
    return R, dR, S, dS, k0, k1

def fvals(data, z, A, B):
    R, dR, S, dS, k0, k1 = data
    zz = mpf(z.numerator)/z.denominator
    f0 = sum((A+B*n)*(S[n]-k0*R[n])*zz**n for n in range(len(R)))
    f1 = sum((B*(S[n]-k0*R[n])+(A+B*n)*(dS[n]-k1*R[n]-k0*dR[n]))*zz**n for n in range(len(R)))
    return f0, f1

# Q_z at 1/326700, obs:legYhatfifth(1) (= REL in check326700.py): 63 Q_z = sum below.
QQ = {(2, 2): -163680, (2, 3): 108570, (2, 5): 20900, (2, 11): 60500, (3, 3): -18810, (3, 5): -39600, (5, 5): -4400,
      (5, 11): 24200, (11, 11): -24200}
QL = {Fr(-1, 2): -12100, Fr(-2): 24200, Fr(-2, 3): 6702, Fr(-3, 2): -10052, Fr(-1, 4): 29040, Fr(-5, 6): 16230,
      Fr(-6, 5): -19475, Fr(-3, 8): -52800, Fr(-2, 9): -29700}
DEN = 63

def F(x): return mpf(x.numerator)/x.denominator
def image():
    """Q_z^inf: q_l -> log l, Li2_p(t) = (1-t)Lambda_p(t) - (t/2) q_p(t)^2 with Lambda_p(t) -> Li2(t) (all t < 1 here)."""
    s = sum(cc*log(l1)*log(l2) for (l1, l2), cc in QQ.items())
    for t, cc in QL.items():
        assert t < 1
        qt = log(abs(F(t)))
        s += cc*((1-F(t))*polylog(2, F(t))-F(t)/2*qt**2)
    return s/DEN

SERIES = [(Fr(1, 300), 1, 32, [2, 3, 5]), (Fr(-1, 1350), 13, 81, [2, 3, 5]), (Fr(1, 8748), 17, 160, [2, 3]),
          (Fr(1, 326700), 1427, 18144, [2, 3, 5, 7, 11])]

if __name__ == '__main__':
    mp.dps = 170; t0 = time.time()
    NS = 200   # terms of f: (108|z|)^200 < 1e-88 already for z = 1/300
    D1 = run(120000, 50, NS); D2 = run(100000, 44, NS)
    L3 = nsum(lambda k: 1/(3*k+1)**2-1/(3*k+2)**2, [0, inf]); kex = L3/4-pi**2/81
    print('# Leg54 archimedean twins; mp.dps=170; kappa extrapolated in powers of n^{-1/3} from n <= N')
    print('kappa(0)  [N=120000,deg=50] =', mp.nstr(D1[4], 80))
    print('  |kappa(0) - (L(2,chi_-3)/4 - pi^2/81)| =', mp.nstr(abs(D1[4]-kex), 3), ' (N=100000,deg=44:', mp.nstr(abs(D2[4]-kex), 3), ')')
    print("kappa'(0) [N=120000,deg=50] =", mp.nstr(D1[5], 80))
    print("  agreement with N=100000,deg=44:", mp.nstr(abs(D1[5]-D2[5]), 3))
    res = {}
    for z, A, B, S in SERIES:
        f0, f1 = fvals(D1, z, A, B); g0, g1 = fvals(D2, z, A, B)
        res[z] = (f0, f1)
        print('\n## z = %s, A+Bn = %d+%dn, S = %s' % (z, A, B, S))
        print('f(0)  =', mp.nstr(f0, 70), '  (agreement %s)' % mp.nstr(abs(f0-g0), 3))
        print("f'(0) =", mp.nstr(f1, 70), '  (agreement %s)' % mp.nstr(abs(f1-g1), 3))
    mp.dps = 60; s3 = sqrt(3)
    print('\n# PSLQ at 60 digits')
    for z, A, B, S in SERIES:
        f0, f1 = res[z]
        logs = [log(l) for l in S]
        r0 = pslq([f0]+logs+[pi*s3], maxcoeff=10**6, maxsteps=10**6)
        print('z=%s  f(0) vs [%s, pi*sqrt3]: %s' % (z, ', '.join('log%d' % l for l in S), r0))
    z = Fr(1, 326700); f0, f1 = res[z]; S = [2, 3, 5, 7, 11]; logs = [log(l) for l in S]
    Qinf = image()
    print('Q_z^inf (1/326700) =', mp.nstr(Qinf, 50))
    basis = [pi**2]+[pi*s3*l for l in logs]+[pi*s3]
    r1 = pslq([f1-Qinf]+basis, maxcoeff=10**6, maxsteps=10**7)
    print("f'(0) - Q_z^inf vs [pi^2, pi*sqrt3*log2, log3, log5, log7, log11, pi*sqrt3]:", r1)
    # identified closed forms, tested at 70 digits
    mp.dps = 72; s3 = sqrt(3); f0, f1 = res[z]; Qinf = image()
    X = (mpf(30)/7*log(2)+mpf(12)/7*log(5)-mpf(24)/7*log(11))   # X_p of Table row 63 under q_l -> log l
    c4z = 4*729*F(z)                                            # T_1 == X_p/(4cz)
    id0 = X/c4z+mpf(6050)/189*pi*s3
    id1 = Qinf-mpf(49825)/378*pi**2+mpf(6050)/189*pi*s3*log(mpf(2**2*5**2*11**2)/3**3)
    print('\n# identities at 1/326700 (residuals at 72 digits; f known to ~71 digits)')
    print("f(0)  = X_inf/(4cz) + (6050/189) pi sqrt3,  X_inf = (30/7)log2 + (12/7)log5 - (24/7)log11, 4cz = 4*729/326700:  residual",
          mp.nstr(abs(f0-id0), 3))
    print("f'(0) = Q_z^inf - (49825/378) pi^2 + (6050/189) pi sqrt3 log(2^2 5^2 11^2/3^3):  residual", mp.nstr(abs(f1-id1), 3))
    # control: the period residuals of obs:legarchtwins / obs:leg8748arch, now at 70 digits
    QZ3 = {Fr(1, 300): ({Fr(-2): Fr(-38, 27), Fr(4): Fr(-46, 243), Fr(5): Fr(100, 81), Fr(-5): Fr(250, 243)},
                        {(2, 2): Fr(124, 243), (2, 3): Fr(-250, 81), (2, 5): Fr(-200, 81), (3, 5): Fr(500, 81), (5, 5): Fr(-175, 243)},
                        Fr(2, 243)*pi**2+Fr(50, 243)*pi*s3*log(mpf(2**2*5**2)/3**5)),
           Fr(-1, 1350): ({Fr(-2): Fr(67, 36), Fr(4): Fr(17, 72), Fr(-5): Fr(25, 72)},
                          {(2, 2): Fr(-2, 3), (2, 3): Fr(25, 6), (2, 5): Fr(-25, 36), (3, 5): Fr(25, 12), (5, 5): Fr(-25, 16)},
                          Fr(201, 432)*pi**2+Fr(100, 432)*pi*s3*log(mpf(2*5**2)/3**3)),
           Fr(1, 8748): ({Fr(-2): Fr(6, 5)}, {(2, 2): Fr(-12, 5), (2, 3): Fr(-6, 5), (3, 3): Fr(-6, 5)},
                         -Fr(3, 5)*pi**2+Fr(2, 5)*pi*s3*log(12))}
    def qlog(t):
        t = abs(t); return log(F(Fr(t.numerator)))-log(F(Fr(t.denominator)))
    print('\n# control: f\'(0) - Q_z^inf - (period residual of the paper), at 72 digits')
    for zz, (Li, Qd, per) in QZ3.items():
        pr = sum(F(cc)*log(a)*log(bb) for (a, bb), cc in Qd.items())
        for t, cc in Li.items():
            lam = (-qlog(t)**2/2-polylog(2, 1/F(t))) if t > 1 else polylog(2, F(t))
            pr += F(cc)*((1-F(t))*lam-F(t)/2*qlog(t)**2)
        print('z=%s: %s' % (zz, mp.nstr(abs(res[zz][1]-pr-per), 3)))
    print('time %.1fs' % (time.time()-t0))
