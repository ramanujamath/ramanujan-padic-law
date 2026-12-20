"""Theorem thm:wronskian one digit further for L8 (lem:L8ep, prop:L8wron2, obs:L8Gamma, cor:L8T1red in sec/digits.tex).

Notation: F = sum v_n x^n, q = mirror map, h = F^2 sqrt(P) = F theta_q x / x, g = 2xh, chi = chi_{-4}, s_p the truncated
companion, E_p = D s_p - x (degrees p, p+1), Psi_chi = sum (g_n - chi p g_{n/p}) n^-3 q^n, Theta = Psi_chi - 2 s_p/F,
Gamma = (chi p g + 2 U(h E_p))/p^3 (= -theta_q^3 U Theta), D = theta^{-2} h^flat, kappa = 2cBz/sqrt(P(z)), c = 32.
 (1) lem:L8ep: 8 s_{p-1} - 384 s_{p-2} == -chi(p) p (mod p^2), all primes 5 <= p < P1.
 (2) obs:L8Gamma: Gamma == (E_{p-3}/4) theta_q^3(1/F) (mod p), first 50 q-coefficients, all primes 5 <= p <= P2.
 (3) (E2_z): A + B (theta F/F)(z) == 0 (mod p^2), Katz expansion of theta F/F (H^M, M=(p+3)/2), ordinary pairs p <= P3.
 (4) prop:L8wron2 / cor:L8T1red at the ordinary pairs p <= P3: kappa (theta_q Theta)(tau_z)/p == 4cz kappa_z ... i.e.
     with Dt = 2 chi z kappa D(tau_z) and U = -chi kappa (theta^{-2}Gamma^flat)(tau_z):
        (kappa theta h(tau_z) - 4cz T_1)/p == Dt + U,  kappa D == -4 c_z E_{p-3},  U == -16 A z chi E_{p-3}  (mod p),
     hence kappa_z = (c_z + 2A)/16, c_z = -6, -46, 14, 34/3, 66 (obs:eisc / the c column of tab:main).
     (the U-part is computed as Xi - Dt from Theta itself at all p <= P3, and from Gamma directly at p <= PG)
Usage: python3 wronskian2.py [P1 [P2 [P3 [PG]]]]  (defaults 1200 61 31 19) -> data/anomalous/outside/conjB_L8_wronskian2.txt
"""
import sys, os
from fractions import Fraction as Fr
from sympy import primerange, euler
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, HERE)
from g1z_padic_check import Ring, revert, modp, vp
from t1_uniform import qx_exact, rec, SER, law, katz_thetah
a_, b_, c_ = 12, 4, 32
CZ = {'1/64': Fr(-6), '1/1600': Fr(-46), '-1/128': Fr(14), '-1/768': Fr(34, 3), '-1/156800': Fr(66)}
def s_mod(p, M):
    S = [0, 1]
    for n in range(2, p):
        P_, Q_ = rec(n); S.append((P_ * S[-1] - Q_ * S[-2]) * pow(n ** 3, -1, M) % M)
    return S
def Dco(S, p, n, M):
    y = lambda k: S[k] if 0 <= k < p else 0
    P_, Q_ = rec(n); return (n ** 3 * y(n) - P_ * y(n - 1) + Q_ * y(n - 2)) % M
def series(p, NN, m):
    pm = p ** m; qx, v = qx_exact(NN + 10)
    R = Ring(pm, NN); qX = R.P([c % pm for c in qx[:NN]]); xq = revert(R, qX)
    Fq = R.comp(R.P([c % pm for c in v[:NN]]), xq); tx = R.theta(xq); g = 2 * R.mul(Fq, tx)
    xqc = [int(c) for c in xq.coeffs()] + [0] * NN
    h = R.mul(Fq, R.mul(R.P([int(c) for c in tx.coeffs()][1:] + [0]), R.inv(R.P(xqc[1:NN] + [0]))))
    return R, qx, v, xq, Fq, g, h
def gamma_coeffs(p, N):
    m = 5; pm = p ** m; NN = p * N + 10
    R, qx, v, xq, Fq, g, h = series(p, NN, m)
    S = s_mod(p, p ** 7)
    Epq = R.comp(R.P([0] * p + [Dco(S, p, p, p ** 7) % pm, Dco(S, p, p + 1, p ** 7) % pm]), xq)
    hE = [int(c) for c in R.mul(h, Epq).coeffs()] + [0] * NN; gc = [int(c) for c in g.coeffs()] + [0] * NN
    chi = 1 if p % 4 == 1 else -1; G = []
    for mm in range(N):
        val = (chi * p * gc[mm] + 2 * hE[p * mm]) % pm
        assert val % p ** 3 == 0, 'Gamma not p-integral'
        G.append((val // p ** 3) % p)
    return G, Fq, h, qx, v, xq
def katz_eval(Rp, ser, qXp, H, N, p, zs):
    sx = Rp.mul(Rp.comp(ser, qXp), Rp.P([1, -4 * a_, 16 * c_]).inverse_sqrt_trunc(N))
    Hc = [int(c) for c in H.coeffs()]
    for M in range(0, 2 * p + 2):
        cs = [int(c) for c in Rp.mul(sx, H.pow_trunc(M, N)).coeffs()] + [0] * N
        if not any(cs[N - 60:N - 10]):
            out = {}
            for z in zs:
                zm = modp(Fr(z), p); Hz = sum(c * pow(zm, i, p) for i, c in enumerate(Hc)) % p
                out[z] = None if Hz == 0 else sum(c * pow(zm, i, p) for i, c in enumerate(cs[:N - 10])) * pow(Hz, -M, p) % p
            return out
    raise RuntimeError('no Katz expansion')
if __name__ == '__main__':
    P1 = int(sys.argv[1]) if len(sys.argv) > 1 else 1200; P2 = int(sys.argv[2]) if len(sys.argv) > 2 else 61
    P3 = int(sys.argv[3]) if len(sys.argv) > 3 else 31
    PG = int(sys.argv[4]) if len(sys.argv) > 4 else 19
    out = []
    ok = n = 0
    for p in primerange(5, P1):
        S = s_mod(p, p * p); chi = 1 if p % 4 == 1 else -1; n += 1; ok += ((8 * S[p - 1] - 384 * S[p - 2] + chi * p) % (p * p) == 0)
    out.append('(1) lem:L8ep at %d/%d primes 5<=p<%d' % (ok, n, P1))
    ok = n = 0
    for p in primerange(5, P2 + 1):
        N = 50; G, Fq, h, qx, v, xq = gamma_coeffs(p, N)
        Rp = Ring(p, N); iF = Rp.inv(Rp.P([int(c) % p for c in Fq.coeffs()[:N]]))
        t3 = [int(c) for c in Rp.theta(Rp.theta(Rp.theta(iF))).coeffs()] + [0] * N
        E = int(euler(p - 3)) % p; n += 1; ok += all((G[k] - E * pow(4, -1, p) * t3[k]) % p == 0 for k in range(N))
    out.append('(2) obs:L8Gamma at %d/%d primes 5<=p<=%d (50 coefficients)' % (ok, n, P2))
    for p in primerange(11, P3 + 1):
        pK = p * p; zs = [z for z in SER if Fr(z).denominator % p]
        # (3) E2_z
        M = (p + 3) // 2; Nn = M * (p - 1) // 2 + p + 80
        from t1_uniform import vint
        vv = vint(Nn + 2); R2 = Ring(pK, Nn); F2 = R2.P([c % pK for c in vv[:Nn]])
        Gt = R2.mul(R2.theta(F2), R2.inv(F2)); H2 = R2.P([c % p for c in vv[:p]])
        cs = [int(c) % pK for c in R2.mul(Gt, H2.pow_trunc(M, Nn)).coeffs()] + [0] * Nn
        assert not any(cs[Nn - 60:Nn - 5])
        # (4) pieces mod p: Xi = theta_q Theta / p from Theta itself (N coefficients); Gamma-based U only for p <= PG
        N = p * p + 3 * p + 200; m = 2 + 3 * 3; pm = p ** m
        R, qx, v, xq, Fq, g, h = series(p, N, m)
        gc = [int(c) for c in g.coeffs()] + [0] * N; chi = 1 if p % 4 == 1 else -1
        psi = [0] * N
        for n_ in range(1, N):
            s_, mm = 0, n_
            while mm % p == 0: mm //= p; s_ += 1
            num = (gc[n_] - (chi * p * gc[n_ // p] if s_ else 0)) % pm
            if s_: num //= p ** (3 * s_)
            psi[n_] = num * pow(mm ** 3, -1, pK) % pK
        S = s_mod(p, pK); RK = Ring(pK, N)
        xqK = RK.P([int(c) % pK for c in xq.coeffs()]); FqK = RK.P([int(c) % pK for c in Fq.coeffs()])
        Th = RK.P(psi) - RK.mul(2 * RK.comp(RK.P(S), xqK), RK.inv(FqK))
        th = [int(c) for c in RK.theta(Th).coeffs()] + [0] * N
        assert all(c % p == 0 for c in th[:N])
        Rp = Ring(p, N); qXp = Rp.P([c % p for c in qx[:N]]); H = Rp.P([c % p for c in v[:p]])
        hc = [int(c) % p for c in h.coeffs()[:N]] + [0] * N
        Dser = Rp.P([hc[k] * pow(k * k, -1, p) % p if k % p else 0 for k in range(N)])
        Xser = Rp.P([(c // p) % p for c in th[:N]])
        vD = katz_eval(Rp, Dser, qXp, H, N, p, zs); vX = katz_eval(Rp, Xser, qXp, H, N, p, zs)
        vG = None
        if p <= PG:
            Gc, Fq2, h2, qx2, v2, xq2 = gamma_coeffs(p, N)
            vG = katz_eval(Rp, Rp.P([Gc[k] * pow(k * k, -1, p) % p if k % p else 0 for k in range(N)]), qXp, H, N, p, zs)
        Qh, Hh, Mh = katz_thetah(p)
        chi = 1 if p % 4 == 1 else -1; E = int(euler(p - 3)) % p; row = []
        for z in zs:
            A, B, W, kap = SER[z]; zf = Fr(z); zm2 = modp(zf, pK)
            Hz2 = sum(c * pow(zm2, i, pK) for i, c in enumerate(Hh)) % pK
            if Hz2 % p == 0: continue
            e2 = (A + B * sum(c * pow(zm2, i, pK) for i, c in enumerate(cs)) * pow(Hz2, -M, pK)) % pK
            Ch = modp(2 * c_ * B * zf, pK) * sum(c * pow(zm2, i, pK) for i, c in enumerate(Qh)) * pow(Hz2, -Mh, pK) % pK
            gap = (Ch - modp(4 * c_ * zf, pK) * law(p, z)[1]) % pK
            k = modp(2 * c_ * B * zf, p); zm = modp(zf, p)
            Dt = 2 * chi * zm * k * vD[z] % p; Xi = k * vX[z] % p; U = (Xi - Dt) % p
            UG = 'n/a' if vG is None else (U == (-chi * k * vG[z]) % p)
            row.append('%s: E2 %s, gap/p==kappa Xi %s, kD==-4c_zE %s, U==-16AzchiE %s, U==-chi kappa th^-2Gamma %s, kappa_z==(c_z+2A)/16 %s' % (
                z, e2 == 0, gap % p == 0 and gap // p == Xi, k * vD[z] % p == modp(-4 * CZ[z], p) * E % p,
                U == (-16 * A * zm * chi * E) % p, UG, kap == (CZ[z] + 2 * A) / 16))
        out.append('(3,4) p=%d: ' % p + '; '.join(row))
    txt = '\n'.join(out); print(txt)
    open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'outside', 'conjB_L8_wronskian2.txt'), 'w').write(txt + '\n')
