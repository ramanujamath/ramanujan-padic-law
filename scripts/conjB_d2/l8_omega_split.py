"""Round 4 (prop:L8Omegasplit): Omega(2s_p/F) == Omega(Psi_chi) + Theta * V(U phi)  (mod p), as q-series.
 (a) Theta has p-integral coefficients vanishing mod p off multiples of p (theta_q Theta == 0 mod p);
 (b) the q-series identity, all computed coefficients;  (c) U phi == phi mod p (computed coefficients);
 (d) values at the ordinary CM points (Katz expansion) for p = 11, 13: Omega(Psi)/s - Omega(Phi)/s == -(Theta V(U phi))/s,
     and the value of (Theta V(U phi))/s; T0 = s_p(z) printed.
Usage: python3 l8_omega_split.py  -> data/anomalous/outside/conjB_d2_L8_omega_split.txt
"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, os.path.join(HERE, '..', 'conjB_L8_companion'))
from fractions import Fraction as Fr
from wronskian2 import series, s_mod, a_, c_
from g1z_padic_check import Ring, modp
from t1_uniform import SER
def kz(Rp, ser, qXp, H, N, p, zs, Mmax):
    sx = Rp.mul(Rp.comp(ser, qXp), Rp.P([1, -4*a_, 16*c_]).inverse_sqrt_trunc(N)); Hc = [int(c) for c in H.coeffs()]
    for M in range(0, Mmax):
        cs = [int(c) for c in Rp.mul(sx, H.pow_trunc(M, N)).coeffs()]+[0]*N
        if not any(cs[N-60:N-10]):
            out = {}
            for z in zs:
                zm = modp(Fr(z), p); Hz = sum(c*pow(zm, i, p) for i, c in enumerate(Hc)) % p
                out[z] = None if Hz == 0 else sum(c*pow(zm, i, p) for i, c in enumerate(cs[:N-10]))*pow(Hz, -M, p) % p
            return out
    return None
out = []
for p in (11, 13, 17, 19, 23):
    m = 7; pm = p**m; Mmax = p*(p+3)//2; N = 6*p*p+400 if p <= 13 else p*p+3*p+300
    R, qx, v, xq, Fq, g, h = series(p, N, m); chi = 1 if p % 4 == 1 else -1
    gc = [int(c) for c in g.coeffs()]+[0]*N; Rp = Ring(p, N); th = Rp.theta
    psi = [0]*N
    for n in range(1, N):
        num = (gc[n]-(chi*p*gc[n//p] if n % p == 0 else 0)) % pm; e = 0; nn = n
        while nn % p == 0: nn //= p; e += 1
        assert num % p**(3*e) == 0
        psi[n] = (num//p**(3*e))*pow(nn**3, -1, p) % p
    Psi = Rp.P(psi)
    xqp = Rp.P([int(c) % p for c in xq.coeffs()]); Fqp = Rp.P([int(c) % p for c in Fq.coeffs()])
    S = s_mod(p, p); Phi = Rp.mul(2*Rp.comp(Rp.P(S), xqp), Rp.inv(Fqp))
    txc = [int(c) for c in th(xqp).coeffs()]+[0]*N; xqc = [int(c) for c in xqp.coeffs()]+[0]*N
    phi = Rp.mul(Rp.P(txc[1:N]+[0]), Rp.inv(Rp.P(xqc[1:N]+[0])))
    def Omega(X):
        Cp = 3*Rp.mul(phi, th(th(X)))+3*Rp.mul(th(phi), th(X))+Rp.mul(th(th(phi)), X)
        cc = [int(c) % p for c in Cp.coeffs()]+[0]*N
        return Rp.P([cc[k]*pow(k*k, -1, p) % p if k % p else 0 for k in range(N)])-Rp.mul(phi, X)
    ph = (list(Phi.coeffs())+[0]*N)[:N]; Thl = [(psi[i]-int(ph[i])) % p for i in range(N)]; Th = Rp.P(Thl)
    ok_a = all(Thl[i] == 0 for i in range(N) if i % p)
    phc = [int(c) for c in phi.coeffs()]+[0]*N
    VUphi = Rp.P([phc[p*(i//p)//p*p] if False else (phc[(i//p)*p] if i % p == 0 else 0) for i in range(N)])
    # V(U phi): coefficient at n = p*k is (U phi)_k = phi_{pk}
    VUphi = Rp.P([phc[i] if i % p == 0 and i < N else 0 for i in range(N)])
    lhs = Omega(Phi)-Omega(Psi)-Rp.mul(Th, VUphi)
    L = [int(c) % p for c in lhs.coeffs()]
    ok_b = all(c == 0 for c in L[:N-10])
    ok_c = all((phc[p*k]-phc[k]) % p == 0 for k in range(N//p))
    line = 'p=%d (a) %s (b) q-series identity through q^%d: %s (c) U phi == phi: %s' % (p, ok_a, N-10, ok_b, ok_c)
    if p <= 13:
        qXp = Rp.P([c % p for c in qx[:N]]); H = Rp.P([c % p for c in v[:p]])
        zs = [z for z in SER if Fr(z).denominator % p]
        vF = kz(Rp, Omega(Phi), qXp, H, N, p, zs, Mmax); vP = kz(Rp, Omega(Psi), qXp, H, N, p, zs, Mmax)
        vT = kz(Rp, Rp.mul(Th, VUphi), qXp, H, N, p, zs, Mmax)
        for z in zs:
            if vF and vF[z] is not None and vP and vT:
                T0 = sum(S[k]*pow(modp(Fr(z), p), k, p) for k in range(p)) % p
                line += '; %s: Omega(Psi)/s - Omega(Phi)/s == -(Theta V(U phi))/s: %s, (Theta V(U phi))/s = %d, T0 = %d' % (
                    z, (vP[z]-vF[z]+vT[z]) % p == 0, vT[z], T0)
    out.append(line); print(line, flush=True)
open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'outside', 'conjB_d2_L8_omega_split.txt'), 'w').write('\n'.join(out)+'\n')
