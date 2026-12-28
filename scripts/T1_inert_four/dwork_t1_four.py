"""The T_1 law for the eleven rational (10,3,9) and L9 series on Dwork's lift x -> x^p, split and inert
(thread "T1 at inert primes for (10,3,9) and L9", round 1, 2026-12-28).  Adapted from
scripts/leg_T1_ss/dwork_t1_leg.py (itself from scripts/L8_T1_ss/dwork_t1.py); same quantities:
   ell_z(V) = 2cz (A V_0 + B V_1),  T_s = 4cz T_1,  c_D = ell_z( Phi(z) vec Y_0(z^p) + w^dag(z) ),
   nu from ell_z Phi(z) T(z->z^p) = nu p ell_z,  L^D = c_D / (lambda - nu p),  lambda = chi_{-3}(p) p^2.
Residuals (valuations printed, 99 = zero mod p^K):
   r1 = L^D - log_p W_z                                   ((G1_z^D), expected mod p^3)
   r2 = c_D - chi p^2 T_s + c z (2 c_z/b + A) p^3 L         (the T_1 law in Dwork form, mod p^4)
with L = L(3-p, chi_{-3}).  Usage: python3 dwork_t1_four.py FAMILY K p1 p2 ...   (FAMILY = 1039 | L9)
"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..'))
from fractions import Fraction as Fr
import cm_line_cfamily as C
from sympy import kronecker_symbol, bernoulli, Rational
FAM = sys.argv[1] if len(sys.argv) > 1 else '1039'
DU = -3
if FAM == '1039':
    a, b, c = 10, 3, 9
    SER = {Fr(1, 100): (3, 16, {2: Fr(2), 5: Fr(-1)}, Fr(-9)),
           Fr(1, 324): (13, 80, {2: Fr(-2), 3: Fr(1)}, Fr(-21)),
           Fr(1, 39204): (899, 9520, {2: Fr(2), 3: Fr(-5, 2), 11: Fr(1, 2)}, Fr(-69)),
           Fr(-1, 108): (13, 56, {2: Fr(-2), 3: Fr(2)}, Fr(24)),
           Fr(-1, 2700): (253, 1976, {2: Fr(-2), 3: Fr(-4), 5: Fr(4)}, Fr(114)),
           Fr(-1, 24300): (2239, 22568, {2: Fr(10), 3: Fr(6), 5: Fr(-8)}, Fr(240)),
           Fr(-1, 12): (3, 8, {2: Fr(2)}, Fr(6)),
           Fr(1, 54): (1, 5, {2: Fr(-1), 3: Fr(1, 2)}, Fr(-33, 8))}
else:
    a, b, c = 9, 3, 27
    SER = {Fr(1, 640332): (58831, 786638, {2: Fr(-2), 7: Fr(-20), 11: Fr(16)}, Fr(-561)),
           Fr(-1, 54): (2, 7, {2: Fr(1)}, Fr(33, 8)),
           Fr(-1, 243): (26, 133, {3: Fr(2)}, Fr(39))}
def Lval(p, mod):
    # L(3-p, chi_{-3}) = -B_{p-2, chi_{-3}}/(p-2) = 3^(p-3) * (B_{p-2}(1/3) - B_{p-2}(2/3)) * (-1/(p-2)); as in leg script
    return Fr(str(bernoulli(p-2, Rational(1, 3)))) / 9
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
    chi = int(kronecker_symbol(DU, p)); C.P = p; mod = p**K
    m = (K+1)*p; M = 2*m+(K+3)*p
    Phi = C.frob_rows(a, b, c, p, M)
    v = seq(1, 2*b, M); s = seq(0, 1, M); y = [2*t for t in s]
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
    hi = range(M-2*p, M)
    def vv(x):
        if x % mod == 0: return K
        k = 0
        while x % p == 0: x //= p; k += 1
        return k
    n0 = min(hi, key=lambda n: vv(NF[n])); v0 = vv(NF[n0])
    # for Leg32/Leg54 the top coefficients of a^m F can all be divisible by p (the terms of F(x^(p^2)) start late),
    # so tau is fixed only modulo p^(K-v0); the residuals below are then meaningful modulo p^(K-v0)
    tau = (-(N0[n0]//p**v0)*pow(NF[n0]//p**v0, -1, mod)) % p**(K-v0) if N0[n0] % p**v0 == 0 else None
    cons = tau is not None and all((N0[n]+tau*NF[n]) % p**(K-v0) == 0 for n in hi)
    PREC = K - v0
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
        Lp = md(Lval(p, mod), mod, p)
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
        r2 = (cD - chi*p*p*Ts + md(c*z*(2*cz/b+A), mod, p)*p**3*Lp) % mod
        r2v = 99 if r2 == 0 else next(k for k in range(K) if r2 % p**(k+1))
        out.append(dict(z=str(z), Hz=Hz, nu=nu, vp_r1=r1v if den else None, vp_r2=r2v))
    return dict(p=p, chi=chi, prec=PREC, tau_cons=cons, vp_tau=(99 if tau == 0 else next(k for k in range(K) if tau % p**(k+1)))), out
if __name__ == '__main__':
    K = int(sys.argv[2])
    for p in map(int, sys.argv[3:]):
        print(run(p, K), flush=True)
