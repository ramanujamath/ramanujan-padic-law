"""The level-one family s = 6, (1/2)(1/6)(5/6), run through the checks of check_manuscript.py.

Constants of the family (the s = 6 column of Table 2 of the manuscript):
    C_n = (6n)!/((3n)! n!^3) = 1728^n a_n,  N = 1728,  t = z/1728,  a(t) = 1 - 1728 t,
    D_0 = a theta^3 - 2592 t theta^2 - 1104 t theta - 120 t,   (beta_0, beta_1, beta_2) = (120, 1104, 2592),
    gamma_6 = 5/72 = beta_0/N,  period equation constant k_6 = 60  (2F1(1/12, 5/12; 1; z)),
    unit factor log H_p = Psi_p(6w) - Psi_p(3w) - 3 Psi_p(w),  mu_6 = (216 - 27 - 3)/6 = 31,
    F_0 = E_4^{1/2},  rho = E_6/E_4^{3/2},  M^(1) := F_0^2 rho = E_6/E_4^{1/2}  (not modular),
    "Fricke": tau -> -1/tau, rho -> -rho;  eta_rho: E_rho -> E_{-rho}, (x, y) -> (-x, i y), mu = i, mu^2 = -1 = -ell.

Checks (same names as in check_manuscript.py; all exact except `cm`, `fricke` and `mu-zeta3`):
  ops, division, Hp      Section 2-3 of the manuscript for s = 6
  periods1               F_0(t(q)) = E_4^{1/2}, dt/t = F_0 rho dq/q, F_0^2 rho = E_6/E_4^{1/2}   (q-series, 30 terms)
  weighted, target       Proposition 4.2 and (4.1) for the 11 level-one series (primes 11 <= p < 100)
  cm                     delta_CM = -B/A at the 11 CM points (Lemma 4.1)
  fricke                 the model E_rho: c4 = 1, c6 = -rho; (x,y) -> (-x, iy) maps E_rho to E_{-rho} with mu = i
  mu-zeta3               L(h,3) = 2 mu_s zeta(3) at levels 4, 3, 2 (exact) and 1 (numerical)
Usage: python3 check_level1_steps.py [check ...]
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
import mpmath as mp
import check_manuscript as cm

FAM6 = dict(ell=1, N=1728, beta=(120, 1104, 2592), mu=31, eps=60,
            parts=lambda n: [(6, 6*n, 1), (3, 3*n, -1), (1, n, -3)])
FAM6['gamma'] = Fr(1, 2)*Fr(1, 6)*Fr(5, 6); FAM6['Lambda'] = None


def fund(m):
    s = 1
    for q, e in sp.factorint(m).items():
        if q == -1: s = -s
        elif e % 2: s *= q
    return s if s % 4 == 1 else 4*s


def rows1():
    import csv, os
    here = os.path.dirname(os.path.abspath(__file__))
    out = []
    for i, r in enumerate(csv.DictReader(open(os.path.join(here, '..', 'data', 'law_table_level1.csv')))):
        d = int(r['d']); A, B = map(int, r['polynomial'].replace('n', '').split('+'))
        z = Fr(r['z']); w = 1 - z; Dr = fund(w.numerator*w.denominator)
        if Dr == 1: pass
        re = '0' if d % 4 == 0 else '1/2'; y2 = f'{d}/4'
        out.append((d, 6, A, B, z, int(r['chi=psi (disc)']), Dr, Fr(r['c']), re, y2, None))
    return out


def install():
    cm.FAM = {6: FAM6}
    cm.ROWS = rows1()


def check_periods1():
    NQ = cm.NQ; one = [Fr(1)] + [Fr(0)]*(NQ - 1)
    E4 = cm.E(4); E6 = [Fr(1)] + [Fr(-504*cm.sigma(5, n)) for n in range(1, NQ)]
    def pw(f, al):
        g = [Fr(0)]*NQ; g[0] = Fr(1)
        for n in range(1, NQ): g[n] = sum((al*k - (n - k))*f[k]*g[n - k] for k in range(1, n + 1))/n
        return g
    rho = cm.qmul(E6, pw(E4, Fr(-3, 2)))
    z = [one[k] - x for k, x in enumerate(cm.qmul(rho, rho))]      # z = 1 - rho^2 = 1728/j
    t = [x/1728 for x in z]
    F0 = [Fr(0)]*NQ; tp = list(one)
    for n in range(NQ):
        c = cm.Cn(6, n); F0 = [F0[k] + c*tp[k] for k in range(NQ)]; tp = cm.qmul(tp, t)
    ok1 = F0 == pw(E4, Fr(1, 2))
    ok2 = cm.qtheta(t) == cm.qmul(t, cm.qmul(F0, rho))
    ok3 = cm.qmul(cm.qmul(F0, F0), rho) == cm.qmul(E6, pw(E4, Fr(-1, 2)))
    jq = cm.qmul([Fr(0)]*0 + z, [Fr(0)]*NQ) if False else None
    return cm.report('periods1', ok1 and ok2 and ok3,
                     f"level 1: F0=E4^(1/2) {ok1}, dt/t=F0 rho dq/q {ok2}, F0^2 rho=E6/E4^(1/2) {ok3}  (to O(q^{NQ}); z=1-rho^2 defines t)")


def check_cm():
    mp.mp.dps = 30; worst = 0
    for row in cm.ROWS:
        d, s, A, B, z, *_ = row; re, y2 = row[8], row[9]
        t0 = cm.tau0(re, y2)
        E = lambda k, t: 1 + {4: 240, 6: -504}[k]*mp.nsum(lambda n: n**(k - 1)*mp.exp(2j*mp.pi*n*t)/(1 - mp.exp(2j*mp.pi*n*t)), [1, mp.inf])
        Th = lambda t: mp.sqrt(E(4, t))
        rz = E(6, t0)/E(4, t0)**1.5
        dl = (1/(2j*mp.pi*Th(t0)*rz))*(2/(2j*mp.im(t0)) + mp.diff(Th, t0)/Th(t0))
        zz = 1 - rz**2
        e = abs(dl + mp.mpf(B)/A) + abs(zz - mp.mpf(z.numerator)/z.denominator)
        worst = max(worst, e)
    return cm.report('cm', worst < 1e-15, f"delta_CM = -B/A and z(tau_0) = z at all 11 level-one points (max error {mp.nstr(worst, 3)})")


def check_fricke():
    x, y, r = sp.symbols('x y rho')
    E = lambda rr: y**2 - (x**3 - x/48 + rr/864)            # c4 = 1, c6 = -rho (Silverman's normalization)
    c4 = 1; c6 = -r
    ok1 = sp.simplify(1728*c4**3/(c4**3 - c6**2) - 1728/(1 - r**2)) == 0    # j = 1728/z
    # (x, y) -> (-x, i y) sends E_rho to E_{-rho}
    img = sp.expand(E(-r).subs({x: -x, y: sp.I*y}, simultaneous=True))
    ok2 = sp.simplify(img + E(r)) == 0
    # eta^* (dx/y) = d(-x)/(i y) = i dx/y,  so mu = i, mu^2 = -1;  eta_{-rho} eta_rho = (x, y) -> (x, -y) = [-1]
    ok3 = sp.simplify((-1)/sp.I - sp.I) == 0
    return cm.report('fricke', ok1 and ok2 and ok3, f"j(E_rho) = 1728/z {ok1}; (x,y)->(-x,iy): E_rho -> E_-rho {ok2}; mu = i, mu^2 = -1 = -ell {ok3}")


def check_mu_zeta3():
    ok = True
    for s, ell, mu in [(2, 4, 3), (3, 3, 5), (4, 2, 10)]:
        ok &= Fr(120, ell*(ell + 1)) == 2*mu                 # L(h_ell, 3) = 120 zeta(3)/(ell(ell+1))
    mus = {s: Fr(sum(e*m**3 for m, _, e in F['parts'](1)), 6) for s, F in list(cm.FAM.items())}
    import level1_closed_form as lc
    mp.mp.dps = 40
    L3 = lc.L3_regularized(lc.h_level1(lc.NT))
    e = abs(L3/mp.zeta(3) - 2*31)
    return cm.report('mu-zeta3', ok and e < 1e-25,
                     f"L(h,3) = 2 mu_s zeta(3): levels 4,3,2 exact {ok}; level 1 (mu=31) to {mp.nstr(e, 3)}")


def check_target1(pmin=11, pmax=100):
    """(4.1) of the manuscript; primes dividing the denominator of c (13 for d = 67, 17 for d = 163) are skipped,
    since there the target is a statement about p * c, not c."""
    allok = True
    for row in cm.ROWS:
        rn, s, A, B, z, Dc, Dr, c, *_ = row; F = cm.FAM[s]; n = 0; ok = True
        for p in sp.primerange(pmin, pmax):
            if (z.numerator*z.denominator*A*B*(1 - z).numerator*Dc*Dr*c.denominator) % p == 0: continue
            d = cm.weighted_data(row, p)
            lhs = d['D3']*pow(d['a'], -1, p) % p
            rhs = (-cm.modp(c, p)*cm.Lneg_modp(Dc, p)*pow(F['beta'][0]*cm.modp(z/F['N'], p), -1, p)) % p
            ok &= lhs == rhs; n += 1
        allok &= cm.report('target', ok, f"d = {rn:3d}: (4.1) at {n} primes in [{pmin},{pmax})")
    return allok


def check_main1(pmax=200):
    """The law at EVERY prime 5 <= p < pmax not dividing den(z) (no other exclusions), as in the manuscript's check `main`.
    Primes dividing den(c) are reported separately: there the law fails (d = 67, p = 13: holds mod p^3 only;
    d = 163, p = 17: holds mod p^2 only), because c p^3 L(3-p,chi) needs L(3-p,chi) beyond mod p."""
    allok = True
    for row in cm.ROWS:
        rn, s, A, B, z, Dc, Dr, c, *_ = row; n = 0; ok = True; exc = []
        for p in sp.primerange(5, pmax):
            if z.denominator % p == 0: continue
            r = (cm.Sp_modp4(row, p) - B*cm.kron(Dc, p)*p) % p**4
            if c.denominator % p == 0:
                k = 0
                while k < 4 and r % p**(k + 1) == 0: k += 1
                exc.append(f"p={p} (p | den c; S_p - B chi(p) p has valuation {k})"); continue
            if Dc % p == 0:      # chi(p) = 0; L(3-p, chi) exactly (Lneg_modp needs p prime to the conductor)
                L = cm.Lneg_exact(Dc, p)
                ok &= cm.vp(L, p) >= 0 and (r - cm.modp(c*p**3*L, p**4)) % p**4 == 0
            else:
                ok &= r % p**3 == 0 and (r//p**3) % p == cm.modp(c, p)*cm.Lneg_modp(Dc, p) % p
            n += 1
        allok &= cm.report('main', ok, f"d = {rn:3d}: all {n} primes 5<=p<{pmax}, p not dividing den(z) den(c)" + (f"; excluded {exc}" if exc else ''))
    return allok


CHECKS = dict(main=check_main1, ops=cm.check_ops, division=cm.check_division, Hp=cm.check_Hp, periods1=check_periods1,
              weighted=cm.check_weighted, target=check_target1, cm=check_cm, fricke=check_fricke, **{'mu-zeta3': check_mu_zeta3})

if __name__ == '__main__':
    install()
    for w in (sys.argv[1:] or list(CHECKS)):
        CHECKS[w]()
