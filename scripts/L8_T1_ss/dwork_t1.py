"""The L8 T_1 law on Dwork's lift x -> x^p (thread "Prove the L8 T1 law at supersingular primes", 2026-12-23).

For L8 = C-family (12,4,32), D y = 2x has the solution y = 2S, S = sum s_n x^n (companion, s_0=0, s_1=1).
lambda = chi_{-4}(p) p^2.  w = lambda vec y(x) - Phi(x) vec y|_{x^p}, w^dag = w + tau vec F with tau fixed by
overconvergence (first entry = N(x)/a(x)^m mod p^K with N of low degree).  For a series (A+Bn, z):
   ell_z(V) = 2cz (A V_0 + B V_1),  T_s = ell_z(vec 2s_p(z)) = 4cz T_1,
   c_D = ell_z( Phi(z) vec Y_0(z^p) + w^dag(z) ),   Y_0 the local solution of D y = 2x with vec Y_0(z) = 0,
   nu from ell_z Phi(z) T(z->z^p) = nu p ell_z,   L^D = c_D / (lambda - nu p).
Prints, mod p^K: nu, H(z) mod p (0 = supersingular), and the residuals
   r1 = L^D - log_p W_z                                (Dwork-side (G1_z), second order: mod p^3 expected)
   r2 = c_D - chi p^2 T_s + 8z(c_z+2A) p^3 E_{p-3}     (the T_1 law in Dwork form, mod p^4)
   r3 = T_1 law residual (direct)                       (mod p^2)
Usage: python3 dwork_t1.py K p1 p2 ...
"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..'))
from fractions import Fraction as Fr
import cm_line_cfamily as C
from sympy import euler, kronecker_symbol
a, b, c = 12, 4, 32
# z: (A, B, {l: a_l} with W_z = prod l^a_l, c_z)
SER = {Fr(1, 64): (1, 6, {2: Fr(-1)}, Fr(-6)),
       Fr(1, 1600): (61, 462, {2: Fr(3), 5: Fr(-2)}, Fr(-46)),
       Fr(-1, 128): (7, 30, {2: Fr(2)}, Fr(14)),
       Fr(-1, 768): (11, 70, {2: Fr(-1), 3: Fr(1)}, Fr(34, 3)),
       Fr(-1, 156800): (2081, 24882, {2: Fr(10, 3), 5: Fr(-2), 7: Fr(2, 3)}, Fr(66))}
def seq(y0, y1, N):
    y = [Fr(y0), Fr(y1)]
    for n in range(2, N):
        P = 2*(2*n-1)*(a*(n-1)**2+a*(n-1)+b); Q = 4*c*(n-1)*(2*n-3)*(2*n-1)
        y.append((P*y[n-1]-Q*y[n-2])/n**3)
    return y
def md(x, mod, p):
    x = Fr(x); assert x.denominator % p, x
    return x.numerator*pow(x.denominator, -1, mod) % mod
def logp(l, p, mod):
    # log_p(l) mod mod via log of l^(p-1) (in 1+pZ_p) divided by (p-1)
    big = mod*p**8
    u = pow(l, p-1, big)
    t = (u-1) % big; s = 0; tk = 1
    for k in range(1, 60):
        tk = tk*t % big
        s = (s + Fr((-1)**(k+1), k)*tk)
    s = Fr(s) / (p-1)
    return md(s, mod, p)
def taylor_Y0(z, p, L=45):
    """vec Y_0 at z^p for theta vec Y = M vec Y + (0,0,2x/a(x)), vec Y_0(z) = 0, as Fractions."""
    import sympy as sp
    u = sp.symbols('u'); X = sp.Rational(z.numerator, z.denominator)+u
    m = C.Mmat_series(a, b, c, z, L)
    aX = 1-4*a*X+16*c*X**2
    fser = sp.series(2*X/aX, u, 0, L).removeO()
    f = [Fr(str(sp.Rational(fser.coeff(u, n)))) for n in range(L)]
    Y = [[Fr(0)]*3]  # Y[n] = coefficient vector of u^n
    for n in range(L-1):
        # theta = (z+u) d/du: coefficient of u^n in theta Y is z(n+1)Y[n+1] + n Y[n]
        rhs = [Y[n][1], Y[n][2], sum(sum(m[j][k]*Y[n-k][j] for j in range(3)) for k in range(n+1)) + f[n]]
        Y.append([(rhs[i]-n*Y[n][i])/(z*(n+1)) for i in range(3)])
    h = z**p - z
    return [sum(Y[n][i]*h**n for n in range(L)) for i in range(3)]
def run(p, K):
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
    N0, _ = C.reconstruct_eval(w[0], ap, Fr(1, 64), p, K, M, m)
    NF, _ = C.reconstruct_eval(v, ap, Fr(1, 64), p, K, M, m)
    hi = range(M-2*p, M); n0 = next(n for n in hi if NF[n] % p)
    tau = (-N0[n0]*pow(NF[n0], -1, mod)) % mod
    cons = all((N0[n]+tau*NF[n]) % mod == 0 for n in hi)
    wd = [[w[r][n]+tau*Fj[r][n] for n in range(M)] for r in range(2)]
    out = []
    for z, (A, B, Wd, cz) in SER.items():
        if z.numerator % p == 0 or z.denominator % p == 0 or (A*B) % p == 0: continue
        az = 1-4*a*z+16*c*z*z
        if az.numerator % p == 0: continue
        zm = md(z, mod, p); am_z = pow(md(az, mod, p), m, mod); iam = pow(am_z, -1, mod)
        def ev(S):
            Nn, d = C.reconstruct_eval(S, ap, z, p, K, M, m)
            assert d < M-2*p, d
            return sum(Nn[n]*pow(zm, n, mod) for n in range(d+1))*iam % mod
        wz = [ev(wd[0]), ev(wd[1])]
        Pz = [[ev([t/p**0 for t in Phi[r][j]]) for j in range(3)] for r in range(3)]
        Y0 = [md(t, mod, p) for t in taylor_Y0(z, p)]
        T = C.transport(a, b, c, z, p); Tm = [[md(T[r][s_], mod, p) for s_ in range(3)] for r in range(3)]
        ell = lambda V: md(2*c*z, mod, p)*(A*V[0]+B*V[1]) % mod
        PY = [sum(Pz[r][j]*Y0[j] for j in range(3)) % mod for r in range(3)]
        cD = (ell(PY)+ell(wz)) % mod
        lPT = [sum((A*Pz[0][j]+B*Pz[1][j])*Tm[j][s_] for j in range(3)) % mod for s_ in range(3)]
        # nu p A = lPT[0]
        nup = lPT[0]*pow(A, -1, mod) % mod
        nu = (nup//p) % p; nu = 1 if nu == 1 else (-1 if nu == p-1 else None)
        Hz = sum(v[k]*z**k for k in range(p)); Hz = md(Hz, p, p)
        sp_ = sum(s[k]*z**k*(A+B*k) for k in range(p)); T1 = md(sp_, mod, p); Ts = md(4*c*z, mod, p)*T1 % mod
        E = int(euler(p-3)) % mod
        lW = sum(md(e, mod, p)*logp(l, p, mod) for l, e in Wd.items()) % mod
        LD = None
        den = lam - nu*p if nu else None
        r1 = None
        if den is not None:
            # c_D/(den): den = p*(chi p - nu), divide carefully: c_D divisible by p
            q, rr = divmod(cD, p)
            dd = (chi*p-nu)
            LD = q*pow(dd, -1, mod//p) % (mod//p)
            r1 = (LD-lW) % (mod//p); r1v = 99 if r1 == 0 else next(k for k in range(K) if r1 % p**(k+1))
        r2 = (cD - chi*p*p*Ts + 8*md(z*(cz+2*A), mod, p)*p**3*E) % mod
        r2v = 99 if r2 == 0 else next(k for k in range(K) if r2 % p**(k+1))
        out.append(dict(z=str(z), Hz=Hz, nu=nu, vp_r1=r1v if den else None, vp_r2=r2v))
    return dict(p=p, chi=chi, tau_cons=cons, vp_tau=(99 if tau == 0 else next(k for k in range(K) if tau % p**(k+1)))), out
if __name__ == '__main__':
    K = int(sys.argv[1])
    for p in map(int, sys.argv[2:]):
        print(run(p, K), flush=True)
