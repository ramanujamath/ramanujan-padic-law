"""Shape of Omega' = p^-2 (w^dag_0 - chi p^2 2 s_p - 2 p^3 x^p xi_0) modulo p^2 as a power series (2026-12-23).
Fits Omega' == alpha*Phi_00(x) + beta*[Phi(x)Phi(x^p)]_00  (mod p^2, all computed degrees) and prints alpha, beta
against chi E_{p-3}/4.  Also tests the second entry with Phi_10 and [Phi Phi^p]_10.
Usage: python3 omega_shape.py p1 p2 ..."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
import cm_line_cfamily as C
from sympy import euler, kronecker_symbol
from dwork_t1 import seq, md, a, b, c
from dwork_split import xi_series
def run(p, K=4):
    chi = int(kronecker_symbol(-4, p)); C.P = p; mod = p**K
    m = (K+1)*p; M = 2*m+(K+3)*p
    Phi = C.frob_rows(a, b, c, p, M)
    v = seq(1, 8, M); s = seq(0, 1, M); y = [2*t for t in s]
    th = lambda S: [n*S[n] for n in range(len(S))]
    def atp(S):
        R = [Fr(0)]*M
        for n in range(0, (M-1)//p+1): R[n*p] = S[n]
        return R
    def smul(X, Y):
        R = [Fr(0)]*M
        for i, x in enumerate(X):
            if x:
                for k in range(M-i):
                    if Y[k]: R[i+k] += x*Y[k]
        return R
    yj = [y, th(y), th(th(y))]; Fj = [v, th(v), th(th(v))]
    lam = chi*p*p
    w = []
    for r in range(2):
        U = [sum(t) for t in zip(*[smul(Phi[r][j], atp(yj[j])) for j in range(3)])]
        w.append([lam*yj[r][n]-U[n] for n in range(M)])
    ap = C.ax_poly(a, c)
    def fixtau(S0, Kp):
        md_ = p**Kp
        N0, _ = C.reconstruct_eval(S0, ap, Fr(1, 64), p, Kp, M, m)
        NF, _ = C.reconstruct_eval(v, ap, Fr(1, 64), p, Kp, M, m)
        hi = range(M-2*p, M); n0 = next(n for n in hi if NF[n] % p)
        t = (-N0[n0]*pow(NF[n0], -1, md_)) % md_
        assert all((N0[n]+t*NF[n]) % md_ == 0 for n in hi)
        return t
    tau = fixtau(w[0], K)
    X0, X1 = xi_series(Phi, p, M)
    k = fixtau(X0, 2)
    xi0 = [X0[n]+k*v[n] for n in range(M)]; xi1 = [X1[n]+k*Fj[1][n] for n in range(M)]
    mod2 = p*p
    s2 = [2*s[n] if n < p else Fr(0) for n in range(M)]
    def red(S): return [md(t, mod2, p) for t in S]
    xp = [Fr(0)]*M; xp[p] = Fr(1)
    O0 = [(w[0][n]+tau*v[n]-chi*p*p*s2[n])/p**2 - 2*p*smul(xp, xi0)[n] for n in range(M)]
    O1 = [(w[1][n]+tau*Fj[1][n]-chi*p*p*th(s2)[n])/p**2 - 2*p*smul(xp, xi1)[n] for n in range(M)]
    PP = [[sum(t) for t in zip(*[smul(Phi[r][j], atp(Phi[j][0])) for j in range(3)])] for r in range(2)]
    o0, o1 = red(O0), red(O1)
    f00, f10 = red(Phi[0][0]), red(Phi[1][0]); g00, g10 = red(PP[0]), red(PP[1])
    E = int(euler(p-3)) % mod2
    # solve o0 = alpha f00 + beta g00 mod p^2 from degrees where generic; use least squares-ish: pick two degrees
    Mval = M - 2*p   # trust region (truncation effects at the top)
    import itertools
    sol = None
    for n1, n2 in itertools.combinations(range(1, 3*p), 2):
        det = (f00[n1]*g00[n2]-f00[n2]*g00[n1]) % mod2
        if det % p: 
            idet = pow(det, -1, mod2)
            al = (o0[n1]*g00[n2]-o0[n2]*g00[n1])*idet % mod2
            be = (f00[n1]*o0[n2]-f00[n2]*o0[n1])*idet % mod2
            sol = (al, be); break
    al, be = sol
    bad0 = [n for n in range(Mval) if (o0[n]-al*f00[n]-be*g00[n]) % mod2]
    bad1 = [n for n in range(Mval) if (o1[n]-al*f10[n]-be*g10[n]) % mod2]
    tgt = chi*E*pow(4, -1, mod2) % mod2
    return dict(p=p, chi=chi, alpha_over_target=al*pow(tgt, -1, mod2) % mod2 if tgt % p else (al, tgt),
                beta_over_target=be*pow(tgt, -1, mod2) % mod2 if tgt % p else (be, tgt),
                nbad0=len(bad0), firstbad0=bad0[:5], nbad1=len(bad1), firstbad1=bad1[:5], Mval=Mval)
if __name__ == '__main__':
    for p in map(int, sys.argv[1:]): print(run(p), flush=True)
