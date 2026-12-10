"""Mahler measure of the B_1 Landau-Ginzburg potential f = (x y + y z + z x + 1)^3/(x y z) at level-one CM points.

CT(f^{2n}) = (6n)!/((3n)! n!^3), so for lambda^2 = j(tau0) > 4096,
    m(lambda - f) = log lambda - sum_{n>=1} C_n / (2 n j^n).
The family is Golyshev's index-2, level-1 family B_1, which is excluded from the Eisenstein-Kronecker theorem of arXiv:2009.09701.
This script looks for relations  m = alpha * Ltilde(g_d, 3) + beta * l_{d1,d2}, where g_d = (1/2) sum_{alpha in O_d} alpha^2 q^{N alpha}
is the weight-3 CM theta series of the order of discriminant -d, Ltilde(g,3) = 2 sqrt(d)/(2 pi)^3 L(g,3), and
l_{d1,d2} = sqrt(|d1 d2|)/(2 pi)^3 L(chi_{d1},2) L(chi_{d2},2).
Usage: python3 level1_mahler_B1.py found     (the three relations found, about 10 s)
       python3 level1_mahler_B1.py           (the original untwisted scan, slow)
"""
import itertools, math
import mpmath as mp
import sympy as sp

mp.mp.dps = 45
M = 4000


def C(n):
    return mp.mpf(math.factorial(6*n))/(math.factorial(3*n)*math.factorial(n)**3)


def mB1(j):
    s = mp.mpf(0); n = 1
    while True:
        t = C(n)/(2*n*mp.mpf(j)**n); s += t
        if abs(t) < mp.mpf(10)**(-mp.mp.dps + 2): break
        n += 1
    return mp.log(mp.sqrt(mp.mpf(j))) - s


def theta_coeffs(d):
    """a_N of g_d = (1/2) sum alpha^2 q^{N(alpha)}, alpha = m + n w in the order of disc -d (units +-1)."""
    if d % 4 == 0:
        w2re, w2im = 0.0, None   # w = sqrt(-d/4)
        Q = lambda m, n: m*m + (d//4)*n*n
        al2 = lambda m, n: (m*m - (d//4)*n*n)            # Re(alpha^2), alpha = m + n i sqrt(d/4)
    else:
        Q = lambda m, n: m*m + m*n + ((1 + d)//4)*n*n    # w = (1 + i sqrt d)/2
        al2 = lambda m, n: ((m + n/2)**2 - d*n*n/4)       # Re(alpha^2)
    a = [mp.mpf(0)]*M
    B = int(math.isqrt(4*M)) + 3
    for m in range(-B, B + 1):
        for n in range(-B, B + 1):
            if m == 0 and n == 0: continue
            N = Q(m, n)
            if 0 < N < M: a[N] += mp.mpf(al2(m, n))/2
    return a


def Lambda(a, N, s, eps, A, k=3):
    x0 = 2*mp.pi/mp.sqrt(N); tot = mp.mpf(0)
    for n in range(1, len(a)):
        if a[n] == 0: continue
        x = x0*n
        if x*min(A, 1/A) > 120: break
        tot += a[n]*(x**(-s)*mp.gammainc(s, x*A) + eps*x**(-(k - s))*mp.gammainc(k - s, x/A))
    return tot


def L3(a, N):
    best = None
    for eps in (1, -1):
        v1, v2 = Lambda(a, N, 3, eps, 1), Lambda(a, N, 3, eps, mp.mpf('1.25'))
        err = abs(v1 - v2)
        if best is None or err < best[0]: best = (err, eps, v1)
    err, eps, lam = best
    return lam/((mp.sqrt(N)/(2*mp.pi))**3*mp.gamma(3)), eps, err


def L2(D):
    if D == 1: return mp.zeta(2)
    f = abs(D)
    return mp.fsum(int(sp.kronecker_symbol(D, r))*mp.zeta(2, mp.mpf(r)/f) for r in range(1, f + 1))/f**2


def fund_discs(maxabs=200):
    out = [1]
    for D in range(-maxabs, maxabs + 1):
        if D in (0, 1): continue
        if (D % 4 == 1 and all(e == 1 for e in sp.factorint(abs(D)).values())) or \
           (D % 4 == 0 and (D//4) % 4 in (2, 3) and all(e == 1 for e in sp.factorint(abs(D//4)).values())):
            out.append(D)
    return out


def Lpm1(D):
    """L'(chi_D, -1) = |D|^{3/2} L(chi_D, 2)/(4 pi) for odd chi_D."""
    return mp.mpf(abs(D))**1.5*L2(D)/(4*mp.pi)


def found_relations():
    """The three relations found (Dec 2026): m(B1; tau0) = L'(g_d x chi_D, 0)/a + L'(chi_D, -1)*b, with D = D_chi of the law,
    checked by PSLQ at 40 digits (tolerance 1e-30); and the ratio of the Dirichlet part to X(tau0).
    Calibration: Samart's f2(256) = (4/3)(L'(g48,0) + 2 L'(chi_-4,-1)) is reproduced by the same pipeline."""
    import json, os
    global M
    mp.mp.dps = 40
    here = os.path.dirname(os.path.abspath(__file__))
    dX = json.load(open(os.path.join(here, '..', 'data', 'level1_deltaX.json')))
    cases = [(8, 8000, -20, -20, -8, 800, 12000), (12, 54000, 5, -15, -3, 300, 12000), (16, 287496, -132, -132, -4, 17424, 16000)]
    for d, j, e, D, dK, N, MM in cases:   # twist chi_e (equal to chi_D up to the CM character), Dirichlet character chi_D
        M = MM
        m = mB1(j); a0 = theta_coeffs(d)
        a = [a0[n]*int(sp.kronecker_symbol(e, n)) for n in range(len(a0))]
        Lg, eps, err = L3(a, N)
        Lam = (mp.sqrt(N)/(2*mp.pi))**3*mp.gamma(3)*Lg          # = L'(g x chi_D, 0) up to sign
        rel = mp.pslq([m, Lam, Lpm1(D)], maxcoeff=10**6, maxsteps=10**6, tol=mp.mpf(10)**-30)
        r0, r1, r2 = rel
        beta = mp.mpf(-r2)/r0
        ratio = beta*Lpm1(D)/mp.mpf(dX[str(d)]['X'])*mp.pi/mp.sqrt(abs(dK))
        print(f"d={d:2d}: m(B1) = {mp.nstr(mp.mpf(-r1)/r0, 8)}*L'(g_{d} x chi_{e},0) + {mp.nstr(beta, 8)}*L'(chi_{D},-1)"
              f"   [level {N}, FE test {mp.nstr(err, 2)}];   Dirichlet part / (sqrt|dK|/pi * X) = {mp.identify(ratio)}")


if __name__ == '__main__':
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == 'found':
        found_relations(); raise SystemExit
    FD = fund_discs(120)
    for d, j, Dchi in [(8, 8000, -20), (12, 54000, -15), (16, 287496, -132), (28, 16581375, -255)]:
        m = mB1(j)
        a = theta_coeffs(d)
        Lg, eps, err = L3(a, d)
        Lt = 2*mp.sqrt(d)/(2*mp.pi)**3*Lg
        print(f'd={d}: m(B1) = {mp.nstr(m, 25)};  L(g_{d},3) = {mp.nstr(Lg, 25)} (eps={eps}, A-test {mp.nstr(err, 3)})')
        found = []
        for d1, d2 in itertools.combinations_with_replacement(FD, 2):
            if not (d1*d2 < 0): continue
            l = mp.sqrt(abs(d1*d2))/(2*mp.pi)**3*L2(d1)*L2(d2)
            rel = mp.pslq([m, Lt, l], maxcoeff=2000, maxsteps=20000, tol=mp.mpf(10)**-30)
            if rel and rel[0] != 0:
                found.append(((d1, d2), rel))
        print('   relations m*r0 + Lt*r1 + l*r2 = 0:', found if found else 'none')
