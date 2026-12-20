"""prop:L8E2z (archimedean input) in sec/digits.tex: for the five L8 series with rational W_z, at the CM point tau_z with
q(tau_z) = q(z) (mirror map), check to 60 digits that A + B (delta_2 F/h)(tau_z) = 0, delta_2 F = theta_q F - F/(2 pi y),
and sum_n (A+Bn) v_n z^n = B/(2 pi y sqrt(P(z))), y = -log|q(z)|/(2 pi).  (lem:ramrelfam proves the first exactly.)
Usage: python3 e2z_archimedean.py -> data/anomalous/outside/conjB_L8_e2z_archimedean.txt
"""
import sys, os
import flint
from mpmath import mp, mpf, sqrt, pi, log
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from t1_uniform import qx_exact
mp.dps = 60
N = 400; flint.ctx.cap = N + 5
qx, v = qx_exact(N + 10); S = flint.fmpq_series
xq = S([0] + [qx[i] for i in range(1, N)]).reversion()
Fq = S(v[:N])(xq); tx = S([i * xq[i] for i in range(N)])
hq = Fq * S([tx[i + 1] for i in range(N - 1)]) * S([xq[i + 1] for i in range(N - 1)]).inv()
c = lambda f, i: mpf(int(f[i].p)) / int(f[i].q)
Fc = [c(Fq, i) for i in range(N)]; hc = [c(hq, i) for i in range(N)]
ev = lambda cs, q: sum(cs[i] * q**i for i in range(len(cs)))
vv = [mpf(1), mpf(8)]
for n in range(2, 3000):
    P = 2 * (2 * n - 1) * (12 * n * n - 12 * n + 4); Q = 128 * (n - 1) * (2 * n - 3) * (2 * n - 1)
    vv.append((P * vv[-1] - Q * vv[-2]) / n**3)
out = []
for A, B, z in [(1, 6, mpf(1) / 64), (61, 462, mpf(1) / 1600), (7, 30, -mpf(1) / 128), (11, 70, -mpf(1) / 768), (2081, 24882, -mpf(1) / 156800)]:
    q0 = sum(mpf(int(qx[i])) * z**i for i in range(1, N))
    y0 = -log(abs(q0)) / (2 * pi); Pz = 1 - 48 * z + 512 * z * z
    ser = sum((A + B * n) * vv[n] * z**n for n in range(3000))
    F0 = ev(Fc, q0); thF = ev([i * Fc[i] for i in range(N)], q0); h0 = ev(hc, q0)
    e = (thF - F0 / (2 * pi * y0)) / h0
    s = f'z={mp.nstr(z,8)}: |A+B e(tau_z)| = {mp.nstr(abs(A+B*e),3)}, |series - B/(2 pi y sqrt P)| = {mp.nstr(abs(ser-B/(2*pi*y0*sqrt(Pz))),3)}'
    print(s); out.append(s)
open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'outside', 'conjB_L8_e2z_archimedean.txt'), 'w').write('\n'.join(out) + '\n')
