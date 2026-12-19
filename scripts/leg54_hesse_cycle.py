"""Leg54: an explicit higher Chow cycle on the Hesse pencil, and its regulator against G_2^{(3)}(tau, i/sqrt3)
(thread 2026-12-19, rem:leg54cycle).

Hesse pencil H_mu : x^3 + y^3 + z^3 = 3 mu x y z.  j(H_mu) = 27 mu^3 (mu^3+8)^3/(mu^3-1)^3, so t = mu^{-3} is the
cubic (Leg54) parameter t = c^3/a^3 of X_0(3), and the Fricke involution t -> 1 - t pairs H_mu with H_mu',
mu^{-3} + mu'^{-3} = 1 (a 3-isogeny; checked against Phi_3).  All members pass through the nine flexes (3-torsion).
Cycle on H_mu x H_mu': C = {(P,Q): P, Q on one line through (0:0:1)}, i.e. u = y/x equal, with F = v_P - v_Q
(v = z/x).  F vanishes only where P = Q is a base point of the pencil (a flex), and has poles only over u = oo
(flexes again), so div F is supported on 3-torsion.  C contains the diagonal only when mu = mu', i.e. t = 1/2.
Regulator: Z = int_C log|F| omega_1 ^ conj(omega_2), omega = du/(v^2 - mu u), summed over the 9 sheets of C -> P^1_u
(a symmetric function of the roots, so no sheet tracking), normalized by the periods mu^{-1} 2F1(1/3,2/3;1;t),
mu'^{-1} 2F1(1/3,2/3;1;1-t) and by conj(tau) (the lattice of H_mu' is (1, -1/(3 tau)) in its own normalization),
and traced over the 9 choices of cube roots (mu, mu').  Claim checked here:
   Z_tr(tau) conj(tau)/Im tau = 8 pi^2 sqrt3 * G_2^{(3)}(tau, i/sqrt3),  G^{(3)} = -(27/2) V (prop:leggreen).
Accuracy of the quadrature (polar grid on the u-plane) about 5e-5.
Output: data/anomalous/outside/leg54_hesse_cycle.txt"""
import numpy as np, cmath, math, sys, os
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from leg_unit_arch import series, ev
def eta(tau):
    q = cmath.exp(2j*math.pi*tau); p = 1
    for n in range(1, 400): p *= (1 - q**n)
    return cmath.exp(2j*math.pi*tau/24)*p
def tparam(tau):
    e1, e3 = eta(tau), eta(3*tau); c3 = 27*e3**9/e1**3; b3 = e1**9/e3**3
    return c3/(b3 + c3)
def f0(t): return complex(mp.hyp2f1(mp.mpf(1)/3, mp.mpf(2)/3, 1, t))
def cubic_roots(mu, u):
    n = len(u); M = np.zeros((n, 3, 3), complex)
    M[:, 0, 1] = 3*mu*u; M[:, 0, 2] = -(1 + u**3); M[:, 1, 0] = 1; M[:, 2, 1] = 1
    return np.linalg.eigvals(M)
def Z(mu, mup, NR, NT):
    s_, ws = np.polynomial.legendre.leggauss(NR); s_ = (s_ + 1)/2; ws = ws/2
    r = s_/(1 - s_); dr = ws/(1 - s_)**2
    th = 2*np.pi*(np.arange(NT) + 0.5)/NT; dth = 2*np.pi/NT; tot = 0j
    for i in range(NR):
        u = r[i]*np.exp(1j*th)
        V1 = cubic_roots(mu, u); V2 = cubic_roots(mup, u)
        a1 = 1/(V1**2 - mu*u[:, None]); a2 = 1/(V2**2 - mup*u[:, None])
        L = np.log(np.abs(V1[:, :, None] - V2[:, None, :]))
        tot += np.sum(np.sum(L*a1[:, :, None]*np.conj(a2[:, None, :]), axis=(1, 2)))*r[i]*dr[i]*dth
    return -2j*tot
mp.mp.dps = 20
E2s, E3s = series('Leg54', 200)
p0 = (mp.zeta(2, mp.mpf(1)/3) - mp.zeta(2, mp.mpf(2)/3))/18
def G3(tau):
    t = tparam(tau)
    return -13.5*float(mp.re(ev(E2s, mp.mpc(t)) + (ev(E3s, mp.mpc(t)) - p0)/(2*mp.pi*tau.imag)))
out = []
def P(s): print(s, flush=True); out.append(s)
w = cmath.exp(2j*math.pi/3); c = 8*math.pi**2*math.sqrt(3)
for tau in [0.1 + 0.8j, -0.2 + 0.7j, 0.3 + 1.0j, 0.05 + 0.6j, -0.4 + 0.9j, 0.45 + 0.75j]:
    t = tparam(tau); mu0 = t**(-1/3); mup0 = (1 - t)**(-1/3); F1, F2 = f0(t), f0(1 - t); tot = 0j
    for a in range(3):
        for b in range(3):
            mu, mup = mu0*w**a, mup0*w**b
            tot += Z(mu, mup, 300, 420)/((F1/mu)*np.conj(F2/mup))
    zz = tot*np.conj(tau)/tau.imag; g = G3(tau)
    P(f'tau={tau} t={t:.5f}  Z_tr conj(tau)/Im tau = {zz:.6f}  8 pi^2 sqrt3 G3 = {c*g:.6f}  rel.diff = {(zz.real - c*g)/(c*g):.1e}')
with open(os.path.join(HERE, '..', 'data', 'anomalous', 'outside', 'leg54_hesse_cycle.txt'), 'w') as fh: fh.write('\n'.join(out) + '\n')
