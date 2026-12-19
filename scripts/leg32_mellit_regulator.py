"""Leg32: the regulator of the explicit cycle (C = {x1 + x2 = 1}, F = y1 - i y2) on E_lam x E_lam, as a function of
tau' in the upper half plane, against the Green function (thread 2026-12-19, thm:leg32cycle (a)).

  R(tau') = int_C log|F| Re(dz1 ^ d zbar2),  z_j the normalized coordinates (lattice Z + Z tau'),
          = int_E 2 Im(y1/y2) log|(y1 - i y2)/(y1 + i y2)| dA(z1)     (the two sheets of C -> E summed),
  claim:  R(tau')/Im tau' = -2 G_2^{Gamma(2)}(tau', i) = 16 V(tau'/2)   (G^{(4)}(tau, i/2) = -8 V(tau), prop:leggreen).
Product Gauss-Legendre rule on the fundamental parallelogram (the integrand has integrable singularities, so the
accuracy is about 1e-5 at N = 400).  Output: data/anomalous/outside/leg32_mellit_regulator.txt"""
import numpy as np, sys, os
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from leg_unit_arch import series, ev
def wp(u, tau, M=40):
    q = np.exp(2j*np.pi*tau); w = np.exp(2j*np.pi*u); s = w/(1 - w)**2 + 1/12.0
    for n in range(1, M):
        qn = q**n; s += qn*w/(1 - qn*w)**2 + qn/w/(1 - qn/w)**2 - 2*qn/(1 - qn)**2
    return (2j*np.pi)**2*s
def reg(tau, N):
    e1 = wp(np.array(0.5), tau); e2 = wp(np.array(tau/2), tau); e3 = wp(np.array((1 + tau)/2), tau)
    lam = (e3 - e2)/(e1 - e2)
    x_, w_ = np.polynomial.legendre.leggauss(N); x_ = (x_ + 1)/2; w_ = w_/2
    U, V = np.meshgrid(x_, x_); W = np.outer(w_, w_); z = U + V*tau
    x1 = (wp(z, tau) - e2)/(e1 - e2); h = 1e-6
    y1 = (wp(z + h, tau) - wp(z - h, tau))/(2*h)/(2*(e1 - e2)**1.5)
    x2 = 1 - x1; y2 = np.sqrt(x2*(x2 - 1)*(x2 - lam))
    integ = 2*np.imag(y1/y2)*np.log(np.abs((y1 - 1j*y2)/(y1 + 1j*y2)))
    return np.sum(W*integ)*np.imag(tau), complex(lam)
mp.mp.dps = 30
E2s, E3s = series('Leg32', 300)
out = []
def P(s): print(s, flush=True); out.append(s)
for taup in [1.25j, 1.5j, 0.3 + 1.3j, -0.2 + 1.6j, 0.5 + 1.2j, 0.8 + 1.3j]:
    R1, lam = reg(taup, 250); R2, _ = reg(taup, 450)
    V = mp.re(ev(E2s, mp.mpc(lam)) + (ev(E3s, mp.mpc(lam)) - mp.catalan/2)/(2*mp.pi*taup.imag/2))
    P(f"tau'={taup}  lam={lam:.6f}  R/Im (N=250) = {R1/taup.imag:.8f}  (N=450) = {R2/taup.imag:.8f}  16V = {float(16*V):.8f}  diff = {R2/taup.imag - float(16*V):.2e}")
with open(os.path.join(HERE, '..', 'data', 'anomalous', 'outside', 'leg32_mellit_regulator.txt'), 'w') as fh: fh.write('\n'.join(out) + '\n')
