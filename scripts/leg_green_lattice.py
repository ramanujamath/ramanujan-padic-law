"""Leg32/Leg54: the plain higher Green function G_2^{(N)}(tau_z, tau_u) by lattice summation (prop:leggreen, obs:legarch).

G_2^{(N)}(t1,t2) = sum_{gamma in Gamma_0(N)/+-1} Q_1(1 + |t1 - gamma t2|^2/(2 Im t1 Im gamma t2)), with the summation and Richardson
extrapolation of g3_green_lattice.py (C = 240, 480, 960), N = 3, tau_u = i/sqrt3 (Leg54) and N = 4, tau_u = i/2 (Leg32).
Then (a) fits V(tau_z) = kappa G + kappa'/(2 pi y) over each family, with V from leg_unit_arch.py at p0 = 0
(expected kappa = -2/K, i.e. G = -(27/2) V and -8 V, and p0 = -kappa'/kappa = L(chi,2)/2);
(b) prints rho_z = sqrt(D_z D_u) G / L_z with L_z = log|W_z| (rational) or (1/2) log|W_z/W_z'| (quadratic);
(c) evaluates p0 = 8 pi^2/(3K) * E_N(tau_u, 2) from a lattice sum of the Eisenstein series.
Accuracy about 1e-8. Usage: python3 scripts/leg_green_lattice.py -> data/anomalous/outside/leg_green_lattice.txt"""
import os, runpy, math
import numpy as np
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__))
green = runpy.run_path(os.path.join(HERE, 'g3_green_lattice.py'), run_name='lib')['green']
A = runpy.run_path(os.path.join(HERE, 'leg_unit_arch.py'), run_name='lib')
mp.mp.dps = 40
out = []
def P(s): print(s, flush=True); out.append(s)
def Gx(t1, t2, N):
    v = [green(t1, t2, N, C) for C in (240, 480, 960)]; return v[-1] + (v[-1] - v[-2])/3
def eis(N, tau, C):
    y = tau.imag; tot = y**2
    for c in range(N, C + 1, N):
        d = np.arange(-60*C, 60*C + 1); d = d[np.gcd(c, d) == 1]; tot += np.sum(y**2/np.abs(c*tau + d)**4)
    return tot
S = {fam: A['series'](fam, 150) for fam in A['FAM']}
TU = {'Leg54': (3, 1j/math.sqrt(3), -12, 27), 'Leg32': (4, 0.5j, -16, 16)}
for fam, (N, tu, Du, K) in TU.items():
    rows = []
    for i, f, z, B, form, Wd in A['SER']:
        if f != fam: continue
        a, b, c = form; tz = (-b + 1j*math.sqrt(4*a*c - b*b))/(2*a); Dz = b*b - 4*a*c
        G = Gx(tz, tu, N); t = A['tz'](fam, z); y = mp.mpf(4*a*c - b*b).sqrt()/(2*a)
        U = A['ev'](S[fam][0], t) + A['ev'](S[fam][1], t)/(2*mp.pi*y)
        if Wd[0] == 'r': L = sum(float(e)*math.log(p) for p, e in Wd[1].items())
        else:
            m_ = Wd[1]; s = math.sqrt(m_)
            L = sum(float(e)*(math.log(abs(float(u) + float(v)*s)) - math.log(abs(float(u) - float(v)*s)))/2 for (u, v), e in Wd[2])
        rho = math.sqrt(Dz*Du)*G/L
        rows.append((i, z, G, float(U), float(1/(2*mp.pi*y)), rho))
        P(f'{fam} {i} z={z} D_z={Dz}  G={G:.10f}  rho_z=sqrt(D_z D_u) G / L_z = {rho:.7f}')
    M = np.array([[r[3], r[4]] for r in rows]); g = np.array([r[2] for r in rows])
    (k1, k2), *_ = np.linalg.lstsq(M, g, rcond=None)
    res = M @ np.array([k1, k2]) - g
    P(f'{fam}: G = {k1:.7f} U + {k2:.7f}/(2 pi y)  -> 1/kappa = {k1:.7f} (expected {-K/2}), p0 = {-k2/k1:.8f}, max residual {abs(res).max():.1e}')
    E = [eis(N, tu, C) for C in (750, 1500, 3000)]; Ex = E[-1] + (E[-1] - E[-2])
    P(f'{fam}: E_N(tau_u,2) = {Ex:.9f}, 8 pi^2/(3K) E = {8*math.pi**2/(3*K)*Ex:.8f}')
P(f'L(chi_-3,2)/2 = {float((mp.zeta(2, mp.mpf(1)/3) - mp.zeta(2, mp.mpf(2)/3))/18):.10f},  Catalan/2 = {float(mp.catalan/2):.10f}')
with open(os.path.join(HERE, '..', 'data', 'anomalous', 'outside', 'leg_green_lattice.txt'), 'w') as fh: fh.write('\n'.join(out) + '\n')
