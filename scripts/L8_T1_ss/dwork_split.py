"""Split of the Dwork-side T_1 law for L8 into an Eisenstein part and a U-part (2026-12-23).
With w^dag, ell_z, T_s as in dwork_t1.py and xi the overconvergent Eisenstein primitive of thm:eisL(1) (free multiple of F
fixed by overconvergence), print per (p, z) mod p:
   K  = 2z ell_z( xi(z) + p^-3 Phi(z) I ) / (-8 z c_z E)          (thm:katzexact(1) mod p: K = 1)
   T  = p^-3 ell_z( Phi(z) vec Y_0(z^p) - 2z Phi(z) I )            (the transport claim: T = 0)
   U  = p^-3 [ell_z(w^dag(z)) - chi p^2 T_s] - 2z ell_z(xi(z))  vs  -16 A z E   (the U-part: ratio 1)
Usage: python3 dwork_split.py p1 p2 ...
"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
import cm_line_cfamily as C
from sympy import euler, kronecker_symbol
from dwork_t1 import SER, seq, md, taylor_Y0, a, b, c
def xi_series(Phi, p, M):
    """xi_0, xi_1 power series (exact) with xi_0(0) = 0, as in conjB_eisenstein_residue_xi.py."""
    def smul(A, B):
        R = [Fr(0)]*M
        for i, x in enumerate(A):
            if x:
                for j in range(M-i): R[i+j] += x*B[j]
        return R
    ax = [Fr(1), Fr(-4*a), Fr(16*c)]+[Fr(0)]*(M-3)
    axp = [Fr(0)]*M
    for k, cf in enumerate([1, -4*a, 16*c]):
        if k*p < M: axp[k*p] = Fr(cf)
    def sinv(A):
        B = [Fr(0)]*M; B[0] = 1/A[0]
        for n in range(1, M): B[n] = -sum(A[k]*B[n-k] for k in range(1, n+1) if A[k])*B[0]
        return B
    iaxp = sinv(axp)
    th = lambda S: [n*S[n] for n in range(M)]
    r0 = [-x/p**2 for x in smul(Phi[0][2], iaxp)]
    r1 = [-x/p**2 for x in smul(Phi[1][2], iaxp)]
    r2 = smul(sinv(ax), [Fr(1)]+[Fr(0)]*(M-1))
    t2 = [-x/p**2 for x in smul(Phi[2][2], iaxp)]
    r2 = [r2[n]+t2[n] for n in range(M)]
    am2 = [Fr(0), Fr(6*a), Fr(-48*c)]; am1 = [Fr(0), Fr(2*(a+2*b)), Fr(-44*c)]
    def pmul(poly, S):
        R = [Fr(0)]*M
        for k, cf in enumerate(poly):
            if cf:
                for n in range(M-k): R[n+k] += cf*S[n]
        return R
    RHS = [x+y+z for x, y, z in zip(pmul([1, -4*a, 16*c], th(th(r0))), pmul([1, -4*a, 16*c], th(r1)), pmul([1, -4*a, 16*c], r2))]
    RHS = [R-u-v for R, u, v in zip(RHS, pmul(am1, r0), pmul(am2, [x+y for x, y in zip(th(r0), r1)]))]
    X = [Fr(0)]*M
    for n in range(1, M):
        val = RHS[n]+2*(2*n-1)*(a*(n-1)**2+a*(n-1)+b)*X[n-1]
        if n >= 2: val -= 4*c*(n-1)*(2*n-3)*(2*n-1)*X[n-2]
        X[n] = val/Fr(n**3)
    return X, [n*X[n]-r0[n] for n in range(M)]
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
    wd = [[w[r][n]+tau*Fj[r][n] for n in range(M)] for r in range(2)]
    X0, X1 = xi_series(Phi, p, M)
    k = fixtau(X0, 1)
    xi = [[X0[n]+k*v[n] for n in range(M)], [X1[n]+k*Fj[1][n] for n in range(M)]]
    res = []
    E = int(euler(p-3))
    for z, (A, B, Wd, cz) in SER.items():
        if z.numerator % p == 0 or z.denominator % p == 0 or (A*B) % p == 0: continue
        az = 1-4*a*z+16*c*z*z
        zm = md(z, mod, p)
        def ev(S, Kp):
            md_ = p**Kp
            Nn, d = C.reconstruct_eval(S, ap, z, p, Kp, M, m)
            assert d < M-2*p, d
            return sum(Nn[n]*pow(zm, n, md_) for n in range(d+1))*pow(pow(md(az, md_, p), m, md_), -1, md_) % md_
        ell = lambda V, md_: md(2*c*z, md_, p)*(A*V[0]+B*V[1]) % md_
        wz = [ev(wd[0], K), ev(wd[1], K)]
        xz = [ev(xi[0], 1), ev(xi[1], 1)]
        Pz = [[ev(Phi[r][j], K) for j in range(3)] for r in range(3)]
        Y0 = [md(t, mod, p) for t in taylor_Y0(z, p)]
        # I^ex: local solution of theta y = M y + (0,0,1/a) vanishing at z, at z^p
        Delta = (md(z, p**(K+3), p)**(p-1) - 1)  # z^p/z - 1, need log
        import math
        # I = (D^3/6, D^2/2, D)/a(z) with D = log(z^p/z); valuations >= 3,2,1 so mod p^4 after Phi(z) needs D mod p^4
        md5 = p**(K+2); u = md(z**(p-1), md5, p)-1; D = 0; t = 1
        for j in range(1, 30):
            t = t*u % md5; D = (D + Fr((-1)**(j+1), j)*t)
        D = md(D, mod, p)
        iaz = pow(md(az, mod, p), -1, mod)
        Iv = [D**3*pow(6, -1, mod)*iaz % mod, D*D*pow(2, -1, mod)*iaz % mod, D*iaz % mod]
        PI = [sum(Pz[r][j]*Iv[j] for j in range(3)) % mod for r in range(3)]
        PY = [sum(Pz[r][j]*Y0[j] for j in range(3)) % mod for r in range(3)]
        Ts = md(4*c*z*sum(s[kk]*z**kk*(A+B*kk) for kk in range(p)), mod, p)
        # K: katzexact mod p (I to the order of thm:eisL is enough mod p)
        kex = (2*md(z, p, p)*(ell(xz, p) + ell([x//p**3 for x in PI], p))) % p if all(x % p**3 == 0 for x in PI) else None
        pred = (-8*md(z*cz, p, p)*E) % p
        Tt = (ell(PY, mod)-2*zm*ell(PI, mod)) % mod
        Uq = (ell(wz, mod)-chi*p*p*Ts) % mod
        assert Uq % p**3 == 0, Uq % p**3
        Uv = (Uq//p**3 - 2*md(z, p, p)*ell(xz, p)) % p
        Upred = (-16*A*md(z, p, p)*E) % p
        Hz = md(sum(v[kk]*z**kk for kk in range(p)), p, p)
        res.append(dict(z=str(z), ss=(Hz == 0), K=(kex*pow(pred, -1, p) % p if pred else ('both0' if kex == 0 else kex)),
                        T_vp=(99 if Tt == 0 else next(j for j in range(K) if Tt % p**(j+1))),
                        U=(Uv*pow(Upred, -1, p) % p if Upred else Uv)))
    return p, res
if __name__ == '__main__':
    for p in map(int, sys.argv[1:]): print(run(p), flush=True)
