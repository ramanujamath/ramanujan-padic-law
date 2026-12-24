"""Round 5 (prop:L8Thetaexact): checks
 (1) Theta = Psi_chi - 2s_p/F equals 2 S_{>=p}/F - chi p^{-2} V(2S/F) exactly (S = sum s_k x^k), q-series to q^{6p}, p = 5, 7;
 (2) the Lucas congruence v_{a+pb} == v_a v_b (mod p) for L8, p <= 23, n < 400;
 (3) (V(phi)/(F s))(tau_z) == eps/H(z) at the ordinary pairs with p = 11, 13 (values from l8_omega_split.py's Katz runs).
"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, os.path.join(HERE, '..', 'conjB_L8_companion'))
from fractions import Fraction as Fr
from math import comb
from t1_uniform import qx_exact
import flint
def Pc(n): return 2*(2*n-1)*(12*n*n-12*n+4)
def Qc(n): return 128*(n-1)*(2*n-3)*(2*n-1)
out = []
for p in (5, 7):
    N = 6*p; flint.ctx.cap = N; Sr = flint.fmpq_series
    qx, v = qx_exact(N+5); xq = Sr([0]+[qx[i] for i in range(1, N)]).reversion(); Fq = Sr(v[:N])(xq)
    s = [Fr(0), Fr(1)]
    for k in range(2, N): s.append((Pc(k)*s[-1]-Qc(k)*s[-2])/Fr(k**3))
    X = lambda cs: sum((flint.fmpq(c.numerator, c.denominator)*xq**i for i, c in enumerate(cs) if c), Sr([0]))
    S = X(s); Sp = X([s[k] if k < p else 0 for k in range(N)]); full = 2*S*Fq.inv()
    chi = 1 if p % 4 == 1 else -1
    Vfull = Sr([full[i//p] if i % p == 0 else 0 for i in range(N)])
    rhs = 2*(S-Sp)*Fq.inv()-flint.fmpq(chi, p*p)*Vfull
    th = lambda f: Sr([f[i]*i for i in range(N)]); g = th(th(th(full)))
    psi = Sr([0]+[(g[n]-(chi*p*g[n//p] if n % p == 0 else 0))/flint.fmpq(n**3) for n in range(1, N)])
    out.append('(1) p=%d: %s' % (p, all((psi-2*Sp*Fq.inv())[i] == rhs[i] for i in range(N))))
u = lambda n: sum(comb(n, k)*comb(2*k, k)*comb(2*n-2*k, n-k) for k in range(n+1))
vv = [comb(2*n, n)*u(n) for n in range(400)]
bad = [(p, a, b) for p in (5, 7, 11, 13, 17, 19, 23) for b in range(400//p) for a in range(p) if a+p*b < 400 and (vv[a+p*b]-vv[a]*vv[b]) % p]
out.append('(2) Lucas failures: %s' % bad)
rho = {11: {'1/64': 10, '-1/128': 3, '-1/768': 7}, 13: {'1/1600': 5, '-1/128': 11}}
for p, d in rho.items():
    for zs, r in d.items():
        z = Fr(zs); zm = z.numerator*pow(z.denominator, -1, p) % p
        H = sum(vv[k]*pow(zm, k, p) for k in range(p)) % p
        P = (1-48*zm+512*zm*zm) % p; eps = 1 if pow(P, (p-1)//2, p) == 1 else -1
        out.append('(3) p=%d z=%s: (V(phi)/(F s))(tau_z) = %d, eps/H(z) = %d' % (p, zs, r, eps*pow(H, -1, p) % p))
txt = '\n'.join(out); print(txt)
open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'outside', 'conjB_d2_L8_theta_exact.txt'), 'w').write(txt+'\n')
