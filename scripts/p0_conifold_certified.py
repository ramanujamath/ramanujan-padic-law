"""Certified value of the constant p0 in V = E2 - (E3 - p0)/log|q| (Observation obs:arch, prop:archprime).

p0 is fixed by V(tau_0) = 0 at the Fricke fixed point tau_0 = i/sqrt6, where x(tau_0) = 1/36 is the conifold point
of the (10,3,9) operator. With Y0 = F0, Y1 = F0 log x + F1, Y2 = F0 log^2 x + 2 F1 log x + 2 F2, J_i = 2 int_0^x Y_i
and L = Y1/Y0 = log q, one has E1 = J0, E2 = J0 L - J1, E3 = (J0 L^2 - 2 J1 L + J2)/2, so V(tau_0)=0 gives
    p0 = (J2 - L^2 J0)/2  at x = 1/36.
We evaluate this by analytic continuation along [0, 1/36]: the x-series (gp, proven tail) gives Y_i, Y_i', Y_i'' and
J_i at x1 = 1/40; the Frobenius basis at w = 1 - 36x = 0 (exponents 0, 0, 1/2; no logarithm; exact rational
coefficients to MW, tail |b_N| <= B 4^N proved by a Sturm-sequence check of sum_k |rec_k/rec_0| 4^-k <= 1) is matched
at w1 = 1/10 and integrated to w = 0. Interval arithmetic throughout (mpmath.iv).
Output: certified enclosures of L(1/36) (checked to contain -2 pi/sqrt 6) and of p0 (checked to contain
L(chi_{-3},2)/2), written with exact dyadic endpoints to data/anomalous/p0_conifold_interval.json."""
import os, subprocess, json
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE) + '/'
XS = ROOT + 'data/anomalous/p0_conifold_xsums.txt'
if not os.path.exists(XS):
    subprocess.run(['gp', '-q', 'scripts/p0_conifold_certified.gp'], cwd=ROOT, stdin=subprocess.DEVNULL, check=True)
from fractions import Fraction as Fr
from mpmath import iv, mp
import sympy as sp
iv.prec = 700; mp.prec = 700
def ivfr(q): q = Fr(q); return iv.mpf(q.numerator) / iv.mpf(q.denominator)
# ---------------- x-series data at x1 = 1/40
x1 = Fr(1, 40); w1 = 1 - 36*x1          # = 1/10
L_ = open(XS).read().split('\n'); KB = int(L_[0].split()[1]); sc = iv.mpf(2)**KB
dat = {}
for ln in L_[1:]:
    if ln: t = ln.split(); dat[t[0]] = [int(u) for u in t[1:]]
T = dat['T'][0]
enc = lambda nn: iv.mpf([nn - T, nn + T]) / sc
Fd = [[enc(u) for u in dat['D%d' % j]] for j in (1, 2, 3)]   # Fd[j][d] = F_j^{(d)}(x1)
Ii = [[enc(u) for u in dat['I%d' % j]] for j in (1, 2, 3)]   # Ii[j][i-1] = sum r^j x^{k+1}/(k+1)^i
l = iv.log(ivfr(x1)); X = ivfr(x1)
# Y0=F0, Y1=F0 l+F1, Y2=F0 l^2+2F1 l+2F2 and derivatives (symbolic)
xs = sp.Symbol('x'); F = [sp.Function('F%d' % j)(xs) for j in range(3)]
Ysym = [F[0], F[0]*sp.log(xs) + F[1], F[0]*sp.log(xs)**2 + 2*F[1]*sp.log(xs) + 2*F[2]]
def ev(expr):
    # substitute derivatives, log(x), x with intervals
    e = sp.expand(expr); out = iv.mpf(0)
    for term in sp.Add.make_args(e):
        val = iv.mpf(1); c, rest = term.as_coeff_Mul()
        val *= ivfr(Fr(int(sp.Rational(c).p), int(sp.Rational(c).q)))
        for fac in sp.Mul.make_args(rest):
            base, ex = fac.as_base_exp()
            if base == xs: v = X**int(ex) if ex > 0 else 1 / X**int(-ex)
            elif base == sp.log(xs): v = l**int(ex)
            elif isinstance(base, sp.Derivative):
                j = int(str(base.expr.func)[1]); d = base.derivative_count; v = Fd[j][d]**int(ex)
            elif base.func.__name__.startswith('F'):
                j = int(base.func.__name__[1]); v = Fd[j][0]**int(ex)
            elif base == 1: v = iv.mpf(1)
            else: raise ValueError(base)
            val *= v
        out += val
    return out
Yx = [[ev(sp.diff(Y, xs, d)) for d in range(3)] for Y in Ysym]
# integrals J_i(x1) = 2 int_0^{x1} Y_i
J0 = 2*Ii[0][0]
J1 = 2*(l*Ii[0][0] - Ii[0][1] + Ii[1][0])
J2 = 2*(l**2*Ii[0][0] - 2*l*Ii[0][1] + 2*Ii[0][2] + 2*(l*Ii[1][0] - Ii[1][1]) + 2*Ii[2][0])
Jx = [J0, J1, J2]
# ---------------- local series at w = 1 - 36x = 0
Nn, rho = sp.symbols('N rho')
rec = [-20736*(Nn+rho)*(Nn+rho-1)*(2*Nn+2*rho-1),
       1296*(Nn+rho-1)*(92*Nn**2+184*Nn*rho-232*Nn+92*rho**2-232*rho+165),
       -3888*(28*Nn**3+84*Nn**2*rho-156*Nn**2+84*Nn*rho**2-312*Nn*rho+297*Nn+28*rho**3-156*rho**2+297*rho-193),
       1296*(Nn+rho-3)*(2*Nn+2*rho-5)*(10*Nn+10*rho-23),
       1296*(Nn+rho-3)*(2*Nn+2*rho-7)*(2*Nn+2*rho-5)]
MW = 460; N0 = 30; RHO = 4
def local(r0, init):
    f = [sp.lambdify(Nn, sp.expand(e.subs(rho, r0)), 'sympy') for e in rec]
    b = list(init)
    for N in range(len(init), MW + 1):
        s = sum(Fr(int(f[k](N))) * b[N-k] for k in range(1, 5) if N-k >= 0)
        b.append(-s / Fr(int(f[0](N))))
    # tail proof: for N >= N0, sum_k |rec_k/rec0| RHO^-k <= 1  (exact, Sturm)
    cs = [sp.expand(e.subs(rho, r0)) for e in rec]
    Pn = sp.Symbol('N')
    lam = 0
    for k in range(1, 5):
        q = sp.cancel(cs[k]/cs[0])
        num, den = sp.fraction(sp.together(q))
        for P in (num, den):
            P = sp.Poly(sp.expand(P), Nn)
            assert P.count_roots(N0, sp.oo) == 0 if P.degree() > 0 else True
        sg = sp.sign(q.subs(Nn, N0))
        lam += sg*q / RHO**k
    D = sp.together(1 - lam); num, den = sp.fraction(D)
    for P in (num, den):
        P = sp.Poly(sp.expand(P), Nn); assert P.degree() <= 0 or P.count_roots(N0, sp.oo) == 0
    assert D.subs(Nn, N0) > 0 and sp.limit(D, Nn, sp.oo) >= 0
    B = max(abs(b[m]) / Fr(RHO)**m for m in range(N0 - 4, N0))
    return b, B
sols = [(Fr(0), [Fr(1), Fr(0)]), (Fr(0), [Fr(0), Fr(1)]), (Fr(1, 2), [Fr(1)])]
loc = []
for r0, init in sols:
    b, B = local(sp.Rational(r0.numerator, r0.denominator), init)
    # |b_n| <= B*RHO^n for n >= N0-4; tail beyond MW at w1 with weights n^d (derivatives) and 1/(n+rho+1) (integral)
    q = RHO * w1; assert q < 1
    def tail(d): return B * Fr(MW+2)**d * q**(MW+1) / (1 - q*(1 + Fr(1, MW+1))**d) / w1**d
    tb = max(tail(0), tail(1), tail(2))
    tbi = ivfr(tb) * iv.mpf([-1, 1])
    W = ivfr(w1); rr = ivfr(r0)
    val = [iv.mpf(0)]*3; integ = iv.mpf(0)
    for nn, bn in enumerate(b):
        if bn == 0: continue
        e = rr + nn; B_ = ivfr(bn)
        val[0] += B_ * W**e
        val[1] += B_ * e * W**(e-1)
        val[2] += B_ * e*(e-1) * W**(e-2)
        integ += B_ * W**(e+1) / (e+1)
    val = [v + tbi for v in val]; integ += tbi*W
    # d/dx = -36 d/dw
    loc.append(([val[0], -36*val[1], 1296*val[2]], integ / 36))   # int_{x1}^{1/36} phi dx = (1/36) int_0^{w1} phi dw
    print('local sol rho=', r0, ' B=', float(B), ' tail ~', float(tb))
# ---------------- connection: Y_i = sum_k c_ik phi_k on (x1, 1/36]
Mx = iv.matrix(3, 3)
for d in range(3):
    for k in range(3): Mx[d, k] = loc[k][0][d]
res = []
for i in range(3):
    rhs = iv.matrix([Yx[i][d] for d in range(3)])
    c = iv.lu_solve(Mx, rhs)
    Yc = c[0]                     # value at w=0: phi_A(0)=1, others 0
    Jc = Jx[i] + 2*sum(c[k]*loc[k][1] for k in range(3))
    res.append((Yc, Jc, c))
Lc = res[1][0] / res[0][0]
p0 = (res[2][1] - Lc**2 * res[0][1]) / 2
pass
print('L(1/36) =', mp.nstr(mp.mpf(Lc.a), 40), ' expected', mp.nstr(-2*mp.pi/mp.sqrt(6), 40), ' width', mp.nstr(mp.mpf(Lc.b-Lc.a), 3))
mp.prec = 700; Lv = (mp.psi(1, mp.mpf(1)/3) - mp.psi(1, mp.mpf(2)/3))/18; Lc_exp = -2*mp.pi/mp.sqrt(6)
print('p0 in [', mp.nstr(mp.mpf(p0.a), 50), ',', mp.nstr(mp.mpf(p0.b), 50), ']  width', mp.nstr(mp.mpf(p0.b-p0.a), 3))
print('L(chi_-3,2)/2 =', mp.nstr(Lv, 50), ' inside:', p0.a <= Lv <= p0.b)
print('L(1/36) contains -2pi/sqrt6:', Lc.a <= Lc_exp <= Lc.b)
print('p0 - L/2 in [', mp.nstr(mp.mpf(p0.a)-Lv, 5), ',', mp.nstr(mp.mpf(p0.b)-Lv, 5), ']')

assert Lc.a <= Lc_exp <= Lc.b and p0.a <= Lv <= p0.b
def dy(v):
    m_, e_ = mp.mpf(v).man_exp; return [str(int(m_)), int(e_)]   # value = man * 2^exp, exact
json.dump({'p0_lo': dy(p0.a), 'p0_hi': dy(p0.b), 'L_lo': dy(Lc.a), 'L_hi': dy(Lc.b),
           'note': 'endpoints are man*2^exp; p0 defined by V(tau_0)=0 at x=1/36'},
          open(ROOT + 'data/anomalous/p0_conifold_interval.json', 'w'), indent=1)
