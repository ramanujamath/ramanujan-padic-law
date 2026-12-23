"""The q-side congruence (U_p) for L8 (2026-12-23).
Theta = Psi_chi - 2 s_p/F,  Psi_chi = sum (g_n - chi p g_{n/p}) n^-3 q^n,  g = 2 F theta_q x,  chi = chi_{-4}(p),
X = sum_{k>=0} sum_{p not| m} h_m m^-3 q^{p^k m},  h = F theta_q x / x.   Test, modulo p^2 and up to q-degree D:
   (U_p)   U Theta - 2 chi p x X  ==  beta_1/F + beta_0 + beta_2 x     for constants beta_i,
and print beta_1 against -E_{p-3}/4 (mod p), beta_2 mod p, and the number of coefficients that fail.
Usage: python3 ulaw_q.py D p1 p2 ...
"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..'))
from fractions import Fraction as Fr
import flint
from sympy import euler
from g1z_padic_check import Ring, revert
a_, b_, c_ = 12, 4, 32
def rec(n): return 2*(2*n-1)*(a_*n*n-a_*n+b_), 4*c_*(n-1)*(2*n-3)*(2*n-1)
def vint(N):
    v = [1, 8]
    for n in range(2, N):
        P, Q = rec(n); v.append((P*v[-1]-Q*v[-2])//n**3)
    return v[:N]
def qx_exact(N):
    flint.ctx.cap = N+5
    v = vint(N+2)
    F = flint.fmpq_series(v, prec=N+1); P = flint.fmpq_series([1, -4*a_, 16*c_], prec=N+1)
    u = [flint.fmpq(c) for c in (P.rsqrt()*F.inv()).coeffs()]+[flint.fmpq(0)]*(N+2)
    e = flint.fmpq_series([u[k+1] for k in range(N)], prec=N).integral().exp()
    ec = e.coeffs(); q = [0]+[ec[k] if k < len(ec) else 0 for k in range(N-1)]
    out = []
    for c in q:
        c = flint.fmpq(c); assert c.q == 1; out.append(int(c.p))
    return out, v
def run(p, D):
    chi = 1 if p % 4 == 1 else -1
    N = p*D+p+5
    e = 0
    while p**(e+1) <= N: e += 1
    pm = p**(3*e+4); P2 = p*p
    qx, v = qx_exact(N+5)
    R = Ring(pm, N); xq = revert(R, R.P([c % pm for c in qx[:N]]))
    Fq = R.comp(R.P([c % pm for c in v[:N]]), xq)
    thx = R.theta(xq)
    g = [int(t) for t in (2*R.mul(Fq, thx)).coeffs()]+[0]*N
    hq = [int(t) for t in R.mul(Fq, R.mul(thx, R.inv(R.P([int(t) for t in xq.coeffs()][1:]+[0])))).coeffs()]+[0]*N
    # h = F theta_q x / x : divide by x/q (unit) and shift
    xoq = R.P(([int(t) for t in xq.coeffs()]+[0]*N)[1:N+1])
    hq = [int(t) for t in R.mul(R.mul(Fq, R.P(([int(t) for t in thx.coeffs()]+[0]*N)[1:N+1])), R.inv(xoq)).coeffs()]+[0]*N
    # s_p and 2 s_p/F as q-series (exact rationals mod pm: s_k, k<p, p-integral)
    s = [Fr(0), Fr(1)]
    for n in range(2, p):
        P_, Q_ = rec(n); s.append((P_*s[-1]-Q_*s[-2])/n**3)
    spoly = R.P([2*t.numerator*pow(t.denominator, -1, pm) % pm for t in s])
    twos = R.mul(R.comp(spoly, xq), R.inv(Fq)); twos = [int(t) for t in twos.coeffs()]+[0]*N
    def vpi(n):
        k = 0
        while n % p == 0: n //= p; k += 1
        return k, n
    # U Theta coefficients for m = 1..D (mod p^2): Theta_{pm} = (g_{pm} - chi p g_m)/(pm)^3 - twos_{pm}
    UT = [0]*(D+1)
    for m in range(1, D+1):
        n = p*m; k, mm = vpi(n)
        num = (g[n]-chi*p*g[m]) % pm
        assert num % p**(3*k) == 0, (m, k)
        val = (num//p**(3*k))*pow(mm**3, -1, pm) % pm
        UT[m] = (val-twos[n]) % P2
    # X up to degree D
    X = [0]*(D+1)
    for n in range(1, D+1):
        k, mm = vpi(n)
        X[n] = hq[mm]*pow(mm**3, -1, P2) % P2
    xs = [int(t) % P2 for t in xq.coeffs()][:D+1]
    xX = [sum(xs[i]*X[n-i] for i in range(1, n)) % P2 for n in range(D+1)]
    L = [(UT[n]-2*chi*p*xX[n]) % P2 for n in range(D+1)]
    iF = [int(t) % P2 for t in R.inv(Fq).coeffs()][:D+1]
    # unknowns b1 (from degree 1,2), b0 (degree 0 via L[0]=0 - b1), b2
    # L_n = b1 iF_n + b0 [n=0] + b2 x_n
    # degree 0: 0 = b1 + b0 ; degrees >= 1: L_n = b1 iF_n + b2 x_n
    import itertools
    sol = None
    for n1, n2 in itertools.combinations(range(1, D+1), 2):
        det = (iF[n1]*xs[n2]-iF[n2]*xs[n1]) % P2
        if det % p:
            idet = pow(det, -1, P2)
            b1 = (L[n1]*xs[n2]-L[n2]*xs[n1])*idet % P2; b2 = (iF[n1]*L[n2]-iF[n2]*L[n1])*idet % P2
            sol = (b1, b2); break
    b1, b2 = sol
    bad = [n for n in range(1, D+1) if (L[n]-b1*iF[n]-b2*xs[n]) % P2]
    E = int(euler(p-3))
    return dict(p=p, D=D, nbad=len(bad), firstbad=bad[:6], b1_vs_mE4=(b1-(-E*pow(4, -1, p))) % p == 0,
                b2_mod_p=b2 % p, b1=b1, b2=b2)
if __name__ == '__main__':
    D = int(sys.argv[1])
    for p in map(int, sys.argv[2:]): print(run(p, D), flush=True)
