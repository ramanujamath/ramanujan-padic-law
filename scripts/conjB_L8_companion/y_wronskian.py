"""Round 11 (Y law): the Wronskian argument of prop:L8wron2 carried to the w-derivative.

 (a) lem:L8epw: with ep(w) = P(p+w) sigma_{p-1}(w) - Q(p+w) sigma_{p-2}(w) and ep1(w) = Q(p+1+w) sigma_{p-1}(w)
     (so E_p(w) = -ep(w) x^p + ep1(w) x^{p+1}): ep(0) == chi p (mod p^2), ep'(0) == 2 chi (mod p),
     ep1(0) == 0 (mod p^2), ep1'(0) == 0 (mod p); also the observed second digits
     ep'(0) == 2chi - p chi (2 + 5 q_p(2)), ep1'(0) == 96 chi p E_{p-3} (mod p^2), all primes 11 <= p < PA.
 (b) prop:L8Ywron: theta_q^3(2 s'_p/F) = 2 h E'_p - C(2 s_p/F), C(Phi) = 3 phi th^2 Phi + 3 th(phi) th Phi + th^2(phi) Phi,
     phi = theta_q x/x, exactly as q-series (to q^{2p+5}) for p = 7, 11, 13.
 (c) thm:L8Yred: Y == chi c_z E_{p-3}/8 - kappa Omega(tau_z)/(4cz) (mod p), Omega = theta_q^{-2}(C(2s_p/F))^flat - phi*2s_p/F,
     Katz expansion as in wronskian2.py, all ordinary pairs 11 <= p <= PC.
Usage: python3 y_wronskian.py [PA [PC]] (defaults 300 31) -> data/anomalous/outside/conjB_L8_y_wronskian.txt
"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
from sympy import primerange, euler
import flint
from t1_uniform import qx_exact, SER
from wronskian2 import series, katz_eval, s_mod, CZ
from g1z_padic_check import Ring, modp
from y_deform import D

def P(n): return 2*(2*n-1)*(12*n*n-12*n+4)
def Q(n): return 128*(n-1)*(2*n-3)*(2*n-1)

def jets(p, m):
    """sigma_k(w) mod (m, w^2) for k < p as pairs (value, derivative); then ep, ep1."""
    mul = lambda x, y: ((x[0]*y[0]) % m, (x[0]*y[1]+x[1]*y[0]) % m)
    inv = lambda x: (pow(x[0], -1, m), (-x[1]*pow(x[0], -2, m)) % m)
    def poly(f, df, k): return (f(k) % m, df(k) % m)
    dP = lambda n: 2*(2*(12*n*n-12*n+4)+(2*n-1)*(24*n-12))
    dQ = lambda n: 128*((2*n-3)*(2*n-1)+2*(n-1)*(2*n-1)+2*(n-1)*(2*n-3))
    n1 = (1, 1); n13 = mul(mul(n1, n1), n1)
    s1 = mul(((-(-1)*1) % m, 0), (1, 0))  # placeholder
    # sigma_1(w) = -(2w-1)(2w+1)/(w+1)^3 = (1-4w^2)/(1+w)^3
    s1 = mul((1, 0), inv(n13))
    sg = [(0, 0), s1]
    for k in range(2, p):
        n3 = (k**3 % m, 3*k*k % m)
        t1 = mul(poly(P, dP, k), sg[-1]); t2 = mul(poly(Q, dQ, k), sg[-2])
        sg.append(mul(inv(n3), ((t1[0]-t2[0]) % m, (t1[1]-t2[1]) % m)))
    a = mul(poly(P, dP, p), sg[p-1]); b = mul(poly(Q, dQ, p), sg[p-2])
    ep = ((a[0]-b[0]) % m, (a[1]-b[1]) % m)
    ep1 = mul(poly(Q, dQ, p+1), sg[p-1])
    return ep, ep1

def part_a(PA, out):
    bad = []
    for p in primerange(11, PA):
        m = p*p; ep, ep1 = jets(p, m); chi = 1 if p % 4 == 1 else -1
        E = int(euler(p-3)) % m; q2 = (pow(2, p-1, p**3)-1)//p % m
        ok = (ep[0]-chi*p) % m == 0 and ep1[0] % m == 0 and ep[1] % p == (2*chi) % p and ep1[1] % p == 0
        ok2 = (ep[1]-(2*chi-p*chi*(2+5*q2))) % m == 0 and (ep1[1]-96*chi*p*E) % m == 0
        if not (ok and ok2): bad.append(p)
    out.append('(a) lem:L8epw (and observed second digits) at all primes 11<=p<%d except %s' % (PA, bad or 'none'))

def part_b(out):
    for p in (7, 11, 13):
        K = 2*p+6; flint.ctx.cap = K; S_ = flint.fmpq_series
        w = D(0, 1); sg = [D(0), (D(-1)*(2*w-1)*(2*w+1))*((w+1)*(w+1)*(w+1)).inv()]
        for k in range(2, p):
            n = w+k; sg.append((n*n*n).inv()*((2*(2*n-1)*(12*n*n-12*n+4))*sg[-1]-(128*(n-1)*(2*n-3)*(2*n-1))*sg[-2]))
        n = w+p; ep = (2*(2*n-1)*(12*n*n-12*n+4))*sg[p-1]-(128*(n-1)*(2*n-3)*(2*n-1))*sg[p-2]
        n = w+p+1; ep1 = (128*(n-1)*(2*n-3)*(2*n-1))*sg[p-1]
        qx, v = qx_exact(K+4); xq = S_([0]+[qx[i] for i in range(1, K)]).reversion()
        xs = lambda cs: sum((flint.fmpq(c.numerator, c.denominator)*xq**i for i, c in enumerate(cs) if c), S_([0]))
        Fq = S_(v[:K])(xq); th = lambda f: S_([f[i]*i for i in range(K)])
        tx = th(xq); phi = S_([tx[i+1] for i in range(K-1)])*S_([xq[i+1] for i in range(K-1)]).inv(); h = Fq*phi
        Phi = 2*xs([sg[k].a for k in range(p)])*Fq.inv()
        Cp = 3*phi*th(th(Phi))+3*th(phi)*th(Phi)+th(th(phi))*Phi
        d = th(th(th(2*xs([sg[k].b for k in range(p)])*Fq.inv())))-(2*h*xs([0]*p+[-ep.b, ep1.b])-Cp)
        out.append('(b) prop:L8Ywron p=%d exact to q^%d: %s' % (p, K-1, all(d[i] == 0 for i in range(K))))

def Ymod(A, B, z, p):
    m = p; zz = modp(z, p)
    mul = lambda x, y: ((x[0]*y[0]) % m, (x[0]*y[1]+x[1]*y[0]) % m)
    inv = lambda x: (pow(x[0], -1, m), (-x[1]*pow(x[0], -2, m)) % m)
    dP = lambda n: 2*(2*(12*n*n-12*n+4)+(2*n-1)*(24*n-12))
    dQ = lambda n: 128*((2*n-3)*(2*n-1)+2*(n-1)*(2*n-1)+2*(n-1)*(2*n-3))
    sg = [(0, 0), inv((1, 3))]
    for k in range(2, p):
        t1 = mul((P(k) % m, dP(k) % m), sg[-1]); t2 = mul((Q(k) % m, dQ(k) % m), sg[-2])
        sg.append(mul(inv((k**3 % m, 3*k*k % m)), ((t1[0]-t2[0]) % m, (t1[1]-t2[1]) % m)))
    return sum((B*sg[k][0]+(A+B*k)*sg[k][1])*pow(zz, k, p) for k in range(p)) % p

def part_c(PC, out):
    for p in primerange(11, PC+1):
        N = p*p+3*p+200; R, qx, v, xq, Fq, g, h = series(p, N, 1); Rp = Ring(p, N); S = s_mod(p, p)
        Phi = Rp.mul(2*Rp.comp(Rp.P(S), xq), Rp.inv(Fq)); th = Rp.theta
        txc = [int(c) for c in th(xq).coeffs()]+[0]*N; xqc = [int(c) for c in xq.coeffs()]+[0]*N
        phi = Rp.mul(Rp.P(txc[1:N]+[0]), Rp.inv(Rp.P(xqc[1:N]+[0])))
        Cp = 3*Rp.mul(phi, th(th(Phi)))+3*Rp.mul(th(phi), th(Phi))+Rp.mul(th(th(phi)), Phi)
        cc = [int(c) % p for c in Cp.coeffs()]+[0]*N
        Om = Rp.P([cc[k]*pow(k*k, -1, p) % p if k % p else 0 for k in range(N)])-Rp.mul(phi, Phi)
        qXp = Rp.P([c % p for c in qx[:N]]); H = Rp.P([c % p for c in v[:p]])
        zs = [z for z in SER if Fr(z).denominator % p]; val = katz_eval(Rp, Om, qXp, H, N, p, zs)
        chi = 1 if p % 4 == 1 else -1; E = int(euler(p-3)) % p; row = []
        for z in zs:
            if val[z] is None: continue
            A, B, W, kap = SER[z]; zf = Fr(z)
            if (A*B) % p == 0: continue
            rhs = (chi*modp(CZ[z], p)*E*pow(8, -1, p)-modp(2*32*B*zf, p)*val[z]*pow(modp(4*32*zf, p), -1, p)) % p
            row.append('%s %s' % (z, Ymod(A, B, zf, p) == rhs))
        out.append('(c) thm:L8Yred p=%d: %s' % (p, ', '.join(row)))

if __name__ == '__main__':
    PA = int(sys.argv[1]) if len(sys.argv) > 1 else 300; PC = int(sys.argv[2]) if len(sys.argv) > 2 else 31
    out = []; part_a(PA, out); part_b(out); part_c(PC, out)
    txt = '\n'.join(out); print(txt)
    open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'outside', 'conjB_L8_y_wronskian.txt'), 'w').write(txt+'\n')
