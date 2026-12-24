#!/usr/bin/env python3
"""L8 at 1/800 (prop:L8m800smallcm, sec/families.tex): checks for the single small CM point formula.
(1) Symbolic: for F holomorphic of weight -2, theta holomorphic of weight 1, and G harmonic of weight 1
    (G = G^+ + a log v + b Gamma(0,4 pi n v) q^{-n}), the integrand <R_{-2}F, theta (x) L_1 G> dmu is d(omega),
    omega = F X dtau - v^{-2} F theta L_1G dtaubar, X = R_1 theta G - theta R_1 G = 2i(theta' G - theta G').
(2) Numerical: the vector-valued input F (weight -2, type rho_L-bar, principal part q^{-1} e_0) of lem:L8archinput(c),
    built from f = eta(2t)^4/eta(4t)^8, and the regularized lift
        Phi^1(z, F) = (4 pi)^{-1} int^reg <R_{-2}F(tau), Theta_L(tau, z)> dmu,
        Theta_L = v sum_{lambda in L'} e(Q(lambda_+) tau + Q(lambda_-) taubar) e_{lambda+L}   (BEY (2.4), (5.1)),
    computed as int over F_1 = {|u|<=1/2, |tau|>=1, v<=1} (Gauss-Legendre) plus the integral over v>=1 of the
    zero mode, which is sum_lambda c_{lambda+L}(-Q(lambda)) (4 pi Q(lambda) v - 2) e^{4 pi Q(lambda_-) v}, integrated in
    closed form with exponential integrals E_1, E_2.  Compared with -2 G_4 at Q1, Q1' (values of l8_800_four_values.txt)
    and at a generic point.  This checks Phi^1 = -2 G_4 (prop:L8m800seesaw, rem:L8archcal(1)) independently of BEY (4.2).
(3) The hypotheses of prop:L8m800smallcm at Q1, Q1': no lambda in L' cap U^perp with c(-Q(lambda)) != 0, Q(lambda) > 0.
Usage: python3 smallcm_lift_800.py -> data/anomalous/families/motz/l8_800_smallcm.txt"""
import os, math, itertools
import numpy as np
import sympy as sp
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '../../data/anomalous/families/motz/l8_800_smallcm.txt')
out = []
def say(s): print(s, flush=True); out.append(s)

# ---------------- (1) symbolic exactness ----------------
u, v = sp.symbols('u v', real=True, positive=True)
tau, taub = u + sp.I * v, u - sp.I * v
d_tau = lambda h: (sp.diff(h, u) - sp.I * sp.diff(h, v)) / 2
d_taub = lambda h: (sp.diff(h, u) + sp.I * sp.diff(h, v)) / 2
R = lambda k, h: 2 * sp.I * d_tau(h) + k * h / v
Lw = lambda h: -2 * sp.I * v**2 * d_taub(h)
e = lambda x: sp.exp(2 * sp.pi * sp.I * x)
m1, m2, a, n = sp.Rational(-1), sp.Rational(1, 3), sp.Rational(5, 7), sp.Rational(2, 3)
Ff = e(m1 * tau) + 3 * e(2 * tau)                 # holomorphic, any weight-(-2) bookkeeping is formal here
th = 1 + 2 * e(m2 * tau)
Gm = a * sp.log(v) - sp.Rational(3, 2) * sp.uppergamma(0, 4 * sp.pi * n * v) * e(-n * tau)
G = e(sp.Rational(1, 5) * tau) + Gm               # harmonic of weight 1: Delta_1 G = 0
Delta1 = lambda h: -v**2 * (sp.diff(h, u, 2) + sp.diff(h, v, 2)) + sp.I * v * (sp.diff(h, u) + sp.I * sp.diff(h, v))
X = R(1, th) * G - th * R(1, G)
A = Ff * X                                        # coefficient of dtau
B = -v**-2 * Ff * th * Lw(G)                      # coefficient of dtaubar
# omega = A dtau + B dtaubar = (A+B) du + i(A-B) dv ; d omega = [d_u(i(A-B)) - d_v(A+B)] du^dv
domega = sp.diff(sp.I * (A - B), u) - sp.diff(A + B, v)
integrand = R(-2, Ff) * th * Lw(G) / v**2           # times du^dv
pts = [(sp.Rational(31, 100), sp.Rational(83, 100)), (sp.Rational(-1, 5), sp.Rational(17, 10)), (sp.Rational(1, 20), sp.Rational(3, 5))]
err = max(abs(complex(sp.N((domega - integrand).subs({u: p, v: q}), 50))) for p, q in pts)
dl = max(abs(complex(sp.N(Delta1(G).subs({u: p, v: q}), 50))) for p, q in pts)
xchk = max(abs(complex(sp.N((X - 2 * sp.I * (d_tau(th) * G - th * d_tau(G))).subs({u: p, v: q}), 50))) for p, q in pts)
say(f'(1) (exact rational points, 50 digits) Delta_1 G = 0: max |Delta_1 G| = {dl:.1e};  X = 2i(theta\' G - theta G\'): {xchk:.1e};  '
    f'd(omega) - <R F, theta L G> dmu at 3 points: {err:.1e}')

# ---------------- (2) the lattice, the Weil representation, the input F ----------------
mp.mp.dps = 40
MUS = [(b, c) for b in range(4) for c in range(4)]          # lambda = [[a, b/4],[c, d]] in (a, b, c, d) <-> mu = (b mod 4, c mod 4)
IDX = {m: i for i, m in enumerate(MUS)}
def qmu(m): return mp.mpf(-m[0] * m[1] % 4) / 4             # Q(mu) = -bc/4 mod 1
def bil(m, k): return mp.mpf(-(m[0] * k[1] + k[0] * m[1]) % 4) / 4
ee = lambda x: mp.expjpi(2 * x)
Tm = mp.diag([ee(qmu(m)) for m in MUS])
Sm = mp.matrix(16, 16)
for i, m in enumerate(MUS):
    for j, k in enumerate(MUS): Sm[j, i] = ee(-bil(m, k)) / 4     # rho(S) e_m = (1/4) sum_k e(-(m,k)) e_k   (n = 2)
Zm = mp.matrix(16, 16)
for i, m in enumerate(MUS): Zm[IDX[((-m[0]) % 4, (-m[1]) % 4)], i] = 1
assert mp.mnorm(Sm * Sm - Zm, 1) < 1e-30 and mp.mnorm((Sm * Tm)**3 - Sm * Sm, 1) < 1e-30
def rho(M):
    a_, b_, c_, d_ = M; Rr = mp.eye(16); A_ = [[a_, b_], [c_, d_]]
    def lm(P, Q_): return [[P[0][0]*Q_[0][0]+P[0][1]*Q_[1][0], P[0][0]*Q_[0][1]+P[0][1]*Q_[1][1]], [P[1][0]*Q_[0][0]+P[1][1]*Q_[1][0], P[1][0]*Q_[0][1]+P[1][1]*Q_[1][1]]]
    while A_[1][0] != 0:
        k = A_[0][0] // A_[1][0]; Rr = Rr * (Tm**k if k >= 0 else (Tm**-1)**(-k)); A_ = lm([[1, -k], [0, 1]], A_)
        Rr = Rr * Sm; A_ = lm([[0, 1], [-1, 0]], A_)
    sg = A_[0][0]; mm = A_[0][1] * sg
    Rr = Rr * (Tm**mm if mm >= 0 else (Tm**-1)**(-mm))
    return Rr * Zm if sg < 0 else Rr
def eta(t): return mp.expjpi(t / 12) * mp.qp(mp.expjpi(2 * t))
fq = lambda t: eta(2 * t)**4 / eta(4 * t)**8
REPS = [(1, 0, 0, 1), (0, -1, 1, 0), (0, -1, 1, 1), (0, -1, 1, -1), (0, -1, 1, 2), (1, 0, 2, 1)]
e0 = mp.matrix(16, 1); e0[IDX[(0, 0)]] = 1
VEC = []
for M in REPS:
    w_ = mp.inverse(rho(M)) * e0
    VEC.append((M, [mp.conj(w_[i]) for i in range(16)]))      # rho-bar(gamma)^{-1} e_0
def Fvec(t):
    s = [mp.mpc(0)] * 16
    for (a_, b_, c_, d_), w_ in VEC:
        val = (c_ * t + d_)**2 * fq((a_ * t + b_) / (c_ * t + d_))
        for i in range(16): s[i] += val * w_[i]
    return s
# transformation check: F(-1/t) = t^{-2} rho-bar(S) F(t)
t0 = mp.mpc(0.13, 1.21); lhs = Fvec(-1 / t0); rv = Fvec(t0)
SB = Sm.apply(mp.conj); rhs = [t0**-2 * sum(SB[i, j] * rv[j] for j in range(16)) for i in range(16)]
say(f'(2) F(-1/tau) = tau^-2 rho-bar(S) F(tau): {float(max(abs(x - y) for x, y in zip(lhs, rhs))):.1e};  '
    f'F(tau+1) = rho-bar(T) F(tau): {float(max(abs(x - mp.conj(Tm[i, i]) * y) for i, (x, y) in enumerate(zip(Fvec(t0 + 1), rv)))):.1e}')
# Fourier coefficients: F_mu(tau) e(Q(mu) tau) is 1-periodic; c_mu(n), n in -Q(mu) + Z
K, y0, NMAX = 96, mp.mpf(1) / 2, 30
mp.mp.dps = 75
samp = [Fvec(mp.mpc(mp.mpf(k) / K - mp.mpf(1) / 2, y0)) for k in range(K)]
COEF = {}
for i, m in enumerate(MUS):
    qm = qmu(m)
    for nn in range(-1, NMAX + 1):
        ex = nn - qm if qm != 0 else mp.mpf(nn)          # exponent n = -Q(mu) + integer
        if ex < -1: continue
        s = mp.mpc(0)
        for k in range(K):
            tt = mp.mpc(mp.mpf(k) / K - mp.mpf(1) / 2, y0)
            s += samp[k][i] * mp.expjpi(-2 * ex * tt)
        c = s / K
        if abs(c) > 1e-12: COEF[(m, ex)] = c
nonint = max(abs(c - mp.nint(c.real)) for c in COEF.values())
pp = {(k[0], float(k[1])): complex(c) for k, c in COEF.items() if k[1] < 0}
say(f'    principal part: {pp};  {len(COEF)} nonzero coefficients up to q^{NMAX}, max distance to Z: {float(nonint):.1e}')
CI = {(k[0], int(mp.nint(4 * k[1]))): int(mp.nint(c.real)) for k, c in COEF.items()}   # exact integer coefficients, exponent*4
mp.mp.dps = 30
def Fser(t, deriv=False):
    F = np.zeros(16, complex); D = np.zeros(16, complex)
    q4 = complex(mp.expjpi(2 * t / 4))
    for (m, e4), c in CI.items():
        z = c * q4**e4; F[IDX[m]] += z; D[IDX[m]] += 2j * math.pi * (e4 / 4) * z
    return (F, D) if deriv else F

# the plane of a pair (z1, z2): X = [[z1, -z1 z2],[1, -z2]]; for lambda = [[a, b/4],[c, d]]:
# (lambda, X) = -a z2 + d z1 - b/4 + c z1 z2 ; Q(lambda_-) = |(lambda,X)|^2 / (X, Xbar), (X, Xbar) = -4 y1 y2
def lattice_pts(Rmaj, z1, z2):
    """all lambda in L' with majorant Q_+ - Q_- <= Rmaj; returns arrays (Q, Q_-, mu index)"""
    y1, y2 = z1.imag, z2.imag
    def lin(x): a_, b_, c_, d_ = x; return -a_ * z2 + d_ * z1 - b_ / 4 + c_ * z1 * z2
    def Qv(x): a_, b_, c_, d_ = x; return a_ * d_ - b_ * c_ / 4
    E = np.eye(4); Mmaj = np.zeros((4, 4))
    def maj(x): return Qv(x) + 2 * abs(lin(x))**2 / (4 * y1 * y2)
    for i in range(4):
        for j in range(4):
            Mmaj[i, j] = (maj(E[i] + E[j]) - maj(E[i]) - maj(E[j])) / 2
    Minv = np.linalg.inv(Mmaj); bnd = [int(math.sqrt(Rmaj * Minv[i, i])) + 1 for i in range(4)]
    grids = np.meshgrid(*[np.arange(-b, b + 1) for b in bnd], indexing='ij')
    Xs = np.stack([g.ravel() for g in grids], axis=1).astype(float)
    mj = np.einsum('ij,jk,ik->i', Xs, Mmaj, Xs); Xs = Xs[mj <= Rmaj + 1e-9]
    a_, b_, c_, d_ = Xs.T
    Q = a_ * d_ - b_ * c_ / 4; L_ = -a_ * z2 + d_ * z1 - b_ / 4 + c_ * z1 * z2
    Qm = -np.abs(L_)**2 / (4 * y1 * y2)
    mu = (np.mod(b_, 4) * 4 + np.mod(c_, 4)).astype(int)
    return Q, Qm, mu, Xs
def Phi1(z1, z2, nodes=28, Rmaj=16.0):
    Q, Qm, mu, Xs = lattice_pts(Rmaj, z1, z2)
    # tail: v >= 1, zero mode
    tail = 0.0
    for q_, qm_, m_ in zip(Q, Qm, mu):
        e4 = int(round(-4 * q_))
        c = CI.get((MUS[m_], e4), 0)
        if c == 0: continue
        x = -4 * math.pi * qm_
        if x < 1e-12:
            assert abs(q_) < 1e-12, ('point on the divisor', q_)
            tail += -2 * c
        else:
            tail += c * (4 * math.pi * q_ * float(mp.expint(1, x)) - 2 * float(mp.expint(2, x)))
    # compact part F_1
    gu, gw = np.polynomial.legendre.leggauss(nodes)
    comp = 0.0
    for xu, wu in zip(gu, gw):
        uu = xu / 2; wu = wu / 2; vlo = math.sqrt(1 - uu * uu)
        for xv, wv in zip(gu, gw):
            vv = vlo + (1 - vlo) * (xv + 1) / 2; wv2 = wv * (1 - vlo) / 2
            t = complex(uu, vv)
            Fv, Dv = Fser(t, True)
            RF = 2j * Dv - 2 * Fv / vv
            Qp = Q - Qm
            terms = vv * np.exp(2j * math.pi * (Qp * t + Qm * t.conjugate()))
            Th = np.bincount(mu, weights=terms.real, minlength=16) + 1j * np.bincount(mu, weights=terms.imag, minlength=16)
            comp += wu * wv2 * (RF @ Th) / vv**2
    return (comp + tail) / (4 * math.pi), len(Q)
vals = {}
for line in open(os.path.join(HERE, '../../data/anomalous/families/motz/l8_800_four_values.txt')):
    if line.startswith('v_1 =') or line.startswith('v_sigma ='):
        vals[line.split('=')[0].strip()] = float(mp.mpf(line.split('=')[1].split()[0]))
s2 = math.sqrt(2)
t1 = complex(1, 3 * s2 / 2); te = complex(0, s2 / 2)
PTS = {'Q1': (t1, te, vals['v_1']), "Q1'": (-1 / (2 * t1), te / (2 * te + 1), vals['v_sigma'])}
for name, (z1, z2, g4) in PTS.items():
    for nodes in (20, 32):
        ph, nl = Phi1(z1, z2, nodes)
        say(f'    {name}: Phi^1 = {ph.real:.13f} (imag {ph.imag:.1e}), -2 G_4 = {-2 * g4:.13f}, difference {abs(ph + 2 * g4):.1e}'
            f'  [{nodes}x{nodes} nodes on F_1, {nl} lattice vectors]')
# a generic point: G_4 by the Eichler-integral method of lem:L8archeichler (scripts/conjB_L8_archimedean_eichler_lib.py)
import sys as _sys
_argv = _sys.argv; _sys.argv = ['lib', '30', '200']; _sys.path.insert(0, os.path.join(HERE, '..'))
import conjB_L8_archimedean_eichler_lib as EL
_sys.argv = _argv
for zg1, zg2 in ((complex(0.17, 1.33), complex(-0.29, 0.71)), (complex(-0.41, 1.12), complex(0.08, 0.93))):
    ph, nl = Phi1(zg1, zg2, 32)
    g4 = float(EL.G4(EL.mpc(zg1.real, zg1.imag), EL.mpc(zg2.real, zg2.imag))[0].real)
    say(f'    generic point ({zg1}, {zg2}): Phi^1 = {ph.real:.13f}, -2 G_4 (Eichler integral) = {-2 * g4:.13f}, '
        f'difference {abs(ph + 2 * g4):.1e}')
# ---------------- (3) the hypotheses at Q1, Q1' ----------------
for name, (z1, z2, g4) in PTS.items():
    Q, Qm, mu, Xs = lattice_pts(40.0, z1, z2)
    perp = [(q_, MUS[m_]) for q_, qm_, m_ in zip(Q, Qm, mu) if abs(qm_) < 1e-9 and q_ > 1e-9]
    bad = [(q_, m_) for q_, m_ in perp if CI.get((m_, int(round(-4 * q_))), 0) != 0]
    say(f'(3) {name}: vectors of L\' cap U^perp with Q <= 40: {len(perp)}, norms {[float(x) for x in sorted(set(round(q_, 3) for q_, _ in perp))[:8]]}...; '
        f'with c(-Q(lambda)) != 0: {len(bad)}')
open(OUT, 'w').write('\n'.join(out) + '\n')
