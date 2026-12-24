"""Certified X_inf(-1/12) for the (10,3,9) series at z = -1/12 (extends prop:xinfcert past |z| < 1/36).

-1/12 lies outside the disc |x| < 1/36 of the x-series, so V is continued along the negative real axis.
The real solutions on x < 0 are (l = log|x|)
    Y0 = F0,  Y1 = F0 l + F1,  Y2 = F0 l^2 + 2 F1 l + 2 F2       (F_j = v^j-coefficients of sum r_k(v) x^k),
the real parts of the Frobenius solutions, and J_i = 2 int_0^x Y_i dx.  With Lh = Y1/Y0 = log|q|:
    E1 = J0,  E2 = J0 Lh - J1,  E3 = (J0 Lh^2 - 2 J1 Lh + J2)/2,  V = E2 - (E3 - p0)/Lh
(the real parts of E2 = J0 L - J1, E3 = (J0 L^2 - 2 J1 L + J2)/2 with L = Lh + i pi; the imaginary parts cancel).
These are the formulas of prop:xinfcert written with J_i, and at x = -1/48 they are evaluated from the x-series.

Continuation: Z = (J, y, theta y, theta^2 y) satisfies Z' = A(x) Z with
    J' = 2y,  y' = (theta y)/x,  (theta y)' = (theta^2 y)/x,
    (theta^2 y)' = [(6-108x) y + (32-396x) theta y + (60-432x) theta^2 y] / ((1-4x)(1-36x)),
from theta^3 - x P(theta) + x^2 Q(theta), P = 2(2t+1)(10t^2+10t+3), Q = 36(t+1)(2t+1)(2t+3).
Around c = -1/12 (t = x - c) the poles are t = 1/12 (x=0), 1/9 (x=1/36), 1/3 (x=1/4), all simple.  After the
diagonal rescaling W (weights below), every entry of W A W^-1 is coefficientwise majorized by m_ij/(1-12t), so
with mu = max_i sum_j m_ij each column of the fundamental matrix Phi (Phi(0)=I) is majorized by (1-12t)^(-mu/12)
(Cauchy majorant: (N+1)Z_{N+1} = sum_k A_k Z_{N-k}).  Phi is evaluated at t1 = x1 - c = 1/16 (ratio 3/4) with the
tail sum_{N>M} binom(N+kappa-1,N) (3/4)^N bounded geometrically, and Z(c) = Phi(t1)^-1 Z(x1).

x-series tail at x1 = -1/48: ||r_k|| <= 36^(k+1-KT) N_KT/32 for k >= KT = 200 (the Sturm-checked bound of
x_inf_certified.gp, rechecked here exactly), times k^m for theta^m.  Everything is ball arithmetic (python-flint).
p0 is the certified conifold enclosure (data/anomalous/p0_conifold_interval.json).
Output: data/anomalous/x_inf_m12_certified.txt."""
import os, sys, json
from fractions import Fraction as Fr
import sympy as sp
from flint import arb, arb_mat, ctx

ctx.prec = 4500
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
a, b, c9 = 10, 3, 9
z = Fr(os.environ.get('XZ', '-1/12')); x1 = Fr(-1, 48); t1 = x1 - z            # t1 = 1/16 for z = -1/12
TEST = z != Fr(-1, 12)     # test mode (XZ=-1/45 etc.): continuation to a point prop:xinfcert also covers
Mx = 2200       # x-series terms
MT = 1800       # Taylor terms at c
KT = 200

def A(q): return arb(q.numerator) / arb(q.denominator)

# ---------------- x-series r_k(v) mod v^3, exact up to KT, then balls
def rec_exact(K):
    R = [[Fr(0)]*3, [Fr(1), Fr(0), Fr(0)]]          # r_{-1}, r_0
    v = sp.Symbol('v')
    out = [R[1]]
    for n in range(1, K+1):
        s = sp.Integer(n) + v; m = s - 1
        f1 = sp.series(2*(2*s-1)*(a*m**2+a*m+b)/s**3, v, 0, 3).removeO()
        g1 = sp.series(4*c9*m*(4*m**2-1)/s**3, v, 0, 3).removeO()
        f1 = [Fr(str(sp.expand(f1).coeff(v, j))) for j in range(3)]
        g1 = [Fr(str(sp.expand(g1).coeff(v, j))) for j in range(3)]
        p1, p2 = R[-1], R[-2]
        new = [sum(f1[i]*p1[j-i] for i in range(j+1)) - sum(g1[i]*p2[j-i] for i in range(j+1)) for j in range(3)]
        R.append(new); out.append(new)
    return out
print('exact recurrence to KT ...', flush=True)
rex = rec_exact(KT)
nrm = lambda p: sum(abs(u) for u in p)
NK = max(nrm([rex[KT][j] - 4*rex[KT-1][j] for j in range(3)]), 32*nrm(rex[KT-1]))
# Sturm check of Lambda(s) <= 36 for s >= KT+1 (same as x_inf_certified.gp)
s = sp.Symbol('s')
fs = 2*(2*s-1)*(a*s**2-a*s+b)/s**3; gs = 4*c9*(s-1)*(2*s-3)*(2*s-1)/s**3
ph = [fs-4, sp.diff(fs, s), sp.diff(fs, s, 2)/2]; ps = [4*fs-16-gs, sp.diff(4*fs-gs, s), sp.diff(4*fs-gs, s, 2)/2]
def sgn(h):
    nu, de = sp.fraction(sp.together(h))
    for P in (sp.Poly(nu, s), sp.Poly(de, s)):
        if sp.real_roots(P) and max(sp.real_roots(P)) >= KT+1: raise SystemExit('sign change')
    return sp.sign(h.subs(s, KT+1))
Lam = sum(sgn(h)*h for h in ph) + sum(sgn(h)*h for h in ps)/32
Dd = sp.together(36 - Lam); nu, de = sp.fraction(Dd)
for P in (sp.Poly(nu, s), sp.Poly(de, s)):
    rr = [r for r in sp.real_roots(P) if r >= KT+1]
    if rr: raise SystemExit('Lambda>36')
assert Dd.subs(s, KT+1) > 0
print('Sturm check ok; Lambda(KT+1) =', float(Lam.subs(s, KT+1)))

# balls beyond KT
r = [[A(u) for u in p] for p in rex]
def coeffs(n):
    nn = arb(n)
    # f(n+v), g(n+v) as truncated v-series, from exact rationals
    return None
v = sp.Symbol('v')
fser = sp.series(2*(2*(s+v)-1)*(a*(s+v-1)**2+a*(s+v-1)+b)/(s+v)**3, v, 0, 3).removeO()
gser = sp.series(4*c9*(s+v-1)*(4*(s+v-1)**2-1)/(s+v)**3, v, 0, 3).removeO()
fco = [sp.lambdify(s, sp.together(sp.expand(fser).coeff(v, j)), 'sympy') for j in range(3)]
gco = [sp.lambdify(s, sp.together(sp.expand(gser).coeff(v, j)), 'sympy') for j in range(3)]
print('ball recurrence to', Mx, flush=True)
for n in range(KT+1, Mx+1):
    f1 = [A(Fr(str(sp.Rational(fco[j](sp.Integer(n)))))) for j in range(3)]
    g1 = [A(Fr(str(sp.Rational(gco[j](sp.Integer(n)))))) for j in range(3)]
    p1, p2 = r[-1], r[-2]
    r.append([sum((f1[i]*p1[j-i] for i in range(j+1)), arb(0)) - sum((g1[i]*p2[j-i] for i in range(j+1)), arb(0)) for j in range(3)])
# sanity: exact agrees with balls at KT
X = A(x1); ax = abs(x1)
def tailsum(m, rho, M):        # sum_{k>M} k^m rho^k  <=  (M+1)^m rho^(M+1) / (1 - rho (1+1/(M+1))^m)
    q = rho * (1 + Fr(1, M+1))**m
    assert q < 1
    return Fr(M+1)**m * rho**(M+1) / (1 - q)
rho = 36*ax
base = NK / 32 * Fr(36)**(1-KT)
def tail(m): return A(base * tailsum(m, rho, Mx))
S = [[arb(0)]*3 for _ in range(3)]      # S[j][m] = theta^m F_j
I = [[arb(0)]*4 for _ in range(3)]      # I[j][i] = sum r^(j) x^(k+1)/(k+1)^i, i = 1..3
xk = arb(1)
for k in range(Mx+1):
    for j in range(3):
        t = r[k][j]*xk
        for m in range(3): S[j][m] += t*k**m
        for i in range(1, 4): I[j][i] += t*X/(k+1)**i
    xk *= X
for j in range(3):
    for m in range(3): S[j][m] += arb(0, tail(m).upper())
    for i in range(1, 4): I[j][i] += arb(0, tail(0).upper())
l = A(-x1).log()
from math import comb, factorial
def Yvec(i):
    """(J_i, Y_i, theta Y_i, theta^2 Y_i) at x1 for the real solution Y_i = i! sum_j l^(i-j)/(i-j)! F_j."""
    Y = [arb(0)]*3
    for j in range(i+1):
        n = i - j; co = arb(factorial(i)) / factorial(n)
        # theta^m (F_j l^n) = sum_e binom(m,e) theta^(m-e)F_j * (n)_e l^(n-e)
        for m in range(3):
            for e in range(m+1):
                if e > n: continue
                Y[m] += co * comb(m, e) * S[j][m-e] * (factorial(n)//factorial(n-e)) * l**(n-e)
    Jv = arb(0)
    for j in range(i+1):
        n = i - j; co = 2*arb(factorial(i)) / factorial(n)
        for mm in range(n+1):
            Jv += co * comb(n, mm) * (-1)**mm * factorial(mm) * l**(n-mm) * I[j][mm+1]
    return [Jv] + Y
def l10r(u): return float((arb(u.rad())+arb(10)**-4000).log()/arb(10).log())
Zx1 = [Yvec(i) for i in range(3)]
print('x1 data log10 widths:', [l10r(u) for u in Zx1[2]], flush=True)

# ---------------- Taylor expansion at c = -1/12 of Z' = A Z, written as m(x) Z' = At(x) Z
xs, ts = sp.symbols('x t')
Dx = (1-4*xs)*(1-36*xs)
mpoly = xs*Dx
At = sp.Matrix([[0, 2*xs*Dx, 0, 0],
                [0, 0, Dx, 0],
                [0, 0, 0, Dx],
                [0, xs*(6-108*xs), xs*(32-396*xs), xs*(60-432*xs)]])
cc = sp.Rational(z.numerator, z.denominator)
mt = sp.Poly(sp.expand(mpoly.subs(xs, cc+ts)), ts).all_coeffs()[::-1]
mt = [Fr(str(u)) for u in mt]
Att = [[sp.Poly(sp.expand(At[i, j].subs(xs, cc+ts)), ts).all_coeffs()[::-1] for j in range(4)] for i in range(4)]
deg = 3
Ak = [[[Fr(str(Att[i][j][k])) if k < len(Att[i][j]) else Fr(0) for j in range(4)] for i in range(4)] for k in range(deg+1)]
# majorant: entries of A = At/m as series in t; weights w
w = [sp.Rational(1), sp.Rational(1, 6), sp.Rational(1, 6), sp.Rational(1, 36)]     # Z~ = W Z, W = diag(w)
def entry_major(i, j):
    """m_ij with |coef_k(w_i A_ij / w_j)| <= m_ij 12^k for all k (exact partial fractions in t)."""
    e = sp.cancel(At[i, j]/mpoly) * w[i] / w[j]
    e = sp.cancel(e.subs(xs, cc+ts))
    if e == 0: return sp.Integer(0)
    pf = sp.apart(e, ts)
    tot = sp.Integer(0); polypart = []
    for term in sp.Add.make_args(pf):
        nu, de = sp.fraction(sp.factor(term))
        if de.free_symbols:                   # rho/(t - t_p): coefficients -rho t_p^(-k-1)
            P = sp.Poly(de, ts); assert P.degree() == 1 and sp.Poly(nu, ts).degree() == 0
            tp = -P.all_coeffs()[1]/P.all_coeffs()[0]; rr = nu/P.all_coeffs()[0]
            assert abs(tp) >= abs(cc)
            tot += abs(rr)/abs(tp)            # |rho| |t_p|^(-k-1) <= (|rho|/|t_p|) R^-k, R = |c| (= 1/12)
        else:
            polypart.append(term)
    # polynomial part: constant only (checked)
    pp = sp.Poly(sp.Add(*polypart) if polypart else sp.Integer(0), ts)
    assert pp.degree() <= 0
    tot += abs(pp.as_expr())
    return tot
Mmaj = [[entry_major(i, j) for j in range(4)] for i in range(4)]
rows = [sum(Mmaj[i]) for i in range(4)]
Rinv = 1/abs(cc)
mu = max(rows); kappa = mu / Rinv
print('row sums of majorants:', [float(u) for u in rows], ' kappa =', float(kappa), flush=True)

# fundamental matrix coefficients Phi_N (4x4), Phi_0 = I; m0 (N+1) Phi_{N+1} = sum_k Ak Phi_{N-k} - sum_{k>=1} m_k (N+1-k) Phi_{N+1-k}
Akb = [arb_mat([[A(u) for u in row] for row in Ak[k]]) for k in range(deg+1)]
mb = [A(u) for u in mt]
T1 = A(t1)
Phis = [arb_mat(4, 4, [1 if i == j else 0 for i in range(4) for j in range(4)])]
Phi_t = Phis[0]; tp = arb(1)
for N in range(0, MT):
    acc = arb_mat(4, 4)
    for k in range(deg+1):
        if N-k >= 0: acc += Akb[k]*Phis[N-k]
    for k in range(1, len(mb)):
        if N+1-k >= 0: acc -= Phis[N+1-k]*(mb[k]*(N+1-k))
    Phis.append(acc*(1/(mb[0]*(N+1))))
    tp *= T1
    Phi_t += Phis[-1]*tp
# tail: |coef_N(Phi~_ij)| <= binom(N+kappa-1, N) 12^N, so tail(t1) <= sum_{N>MT} binom(N+kappa-1,N) (3/4)^N
rt = Fr(int(Rinv))*abs(t1) if TEST else Fr(12)*t1
kap = Fr(str(kappa)) if not isinstance(kappa, sp.Rational) else Fr(int(kappa.p), int(kappa.q))
# term_N = binom(N+kappa-1,N) rt^N, computed as a ball upper bound; ratio term_{N+1}/term_N = (N+kappa)/(N+1) rt, at most q for N >= MT+1
lt = (A(kap)+MT+1).lgamma() - A(kap).lgamma() - arb(MT+2).lgamma() + arb(MT+1)*A(rt).log()   # log term_{MT+1}
q = (Fr(MT+1)+kap)/(MT+2)*rt
assert q < 1
tailPhi = lt.exp()/(1-A(q))
tailPhi = arb(0, tailPhi.upper())
Wd = [A(Fr(str(u))) for u in w]
for i in range(4):
    for j in range(4):
        Phi_t[i, j] += tailPhi * Wd[j] / Wd[i]    # Phi = W^-1 Phi~ W
print('tail of Phi at t1 <', float(tailPhi.upper()), flush=True)

# ---------------- values at c
Zc = []
for i in range(3):
    col = arb_mat([[u] for u in Zx1[i]])
    Zc.append(Phi_t.solve(col))
J = [Zc[i][0, 0] for i in range(3)]; Y = [Zc[i][1, 0] for i in range(3)]

# ---------------- the continued mirror map: Y0 > 0 on [x2, 0) and log|q| > -pi at x2 = -1/12 - 1/1000
# (so q(x) = -exp(Y1/Y0) is analytic on (x2, 0), x(tau(x)) = x there, tau((x2,0)) is the ray 1/2 + iy, y > y(x2),
#  y(x2) < 1/2; hence tau(-1/12) is the unique point of that ray with x = -1/12, i.e. (1+i)/2.)
def phi_row_coeffs(row, vec):
    return [(Phis[N]*vec)[row, 0] for N in range(len(Phis))]
def horner(co, tb):
    acc = arb(0)
    for u in reversed(co): acc = acc*tb + u
    return acc
a0 = phi_row_coeffs(1, Zc[0]); a1 = phi_row_coeffs(1, Zc[1])
tl0 = tailPhi * sum((Wd[j]/Wd[1]*abs(Zc[0][j, 0]) for j in range(4)), arb(0))
tl1 = tailPhi * sum((Wd[j]/Wd[1]*abs(Zc[1][j, 0]) for j in range(4)), arb(0))
x2 = z - Fr(1, 1000); t2 = x2 - z
Y0x2 = horner(a0, A(t2)) + arb(0, tl0.upper()); Y1x2 = horner(a1, A(t2)) + arb(0, tl1.upper())
Lh2 = Y1x2 / Y0x2
minY0 = None
npc = 160
for k in range(npc):                                   # t in [t2, t1] in npc pieces (majorant valid for |t| <= t1)
    lo_, hi_ = t2 + (t1 - t2)*Fr(k, npc), t2 + (t1 - t2)*Fr(k+1, npc)
    tb = (A(lo_) + A(hi_))/2 + arb(0, ((A(hi_) - A(lo_))/2).upper())
    val = horner(a0, tb) + arb(0, tl0.upper())
    minY0 = val if minY0 is None else (val if val.lower() < minY0.lower() else minY0)
r0 = [rk[0] for rk in r]
npx = 160
for k in range(npx):                                   # x in [x1, 0] in npx pieces, x-series of F0 + tail
    lo_, hi_ = x1*Fr(k+1, npx), x1*Fr(k, npx)
    xb = (A(lo_) + A(hi_))/2 + arb(0, ((A(hi_) - A(lo_))/2).upper())
    val = horner(r0, xb) + arb(0, tail(0).upper())
    minY0 = val if val.lower() < minY0.lower() else minY0
print('min of Y0 on [x2, 0) >=', float(minY0.lower()), '  log|q| at x2 =', Lh2.str(20), flush=True)
assert minY0.lower() > 0 and Lh2.lower() > -arb.pi().upper()
Lh = Y[1]/Y[0]
from flint import arb as _a
pi = _a.pi()
d = json.load(open(ROOT + '/data/anomalous/p0_conifold_interval.json'))
e2 = lambda tt: arb(int(tt[0])) * arb(2)**int(tt[1])
lo, hi = e2(d['p0_lo']), e2(d['p0_hi'])
p0 = (lo + hi)/2; p0 = p0 + arb(0, ((hi - lo)/2).upper()) + arb(0, (lo.rad() + hi.rad()))
E2 = J[0]*Lh - J[1]
E3 = (J[0]*Lh**2 - 2*J[1]*Lh + J[2])/2
V = E2 - (E3 - p0)/Lh
B = {Fr(-1,12): 8, Fr(-1,45): 7, Fr(-1,108): 56}[z]
P = 1 - 4*a*z + 16*c9*z*z
Xinf = 2*c9*B*A(z)*V/A(P).sqrt()
target = 2*arb(2).log()          # W_{-1/12} = 2^2
diff = Xinf - target
import math
def l10(u): return float(abs(u).upper().log()/arb(10).log())
lines = []
lines.append(f'z = -1/12, x1 = -1/48, Mx = {Mx}, MT = {MT}, prec = {ctx.prec} bits, kappa = {float(kappa)}')
lines.append(f'Y0 > {float(minY0.lower()):.3f} on [-1/12-1/1000, 0); log|q| at -1/12-1/1000 = {Lh2.str(15)} > -pi')
lines.append(f'log|q(tau)| = Y1/Y0 at -1/12: {Lh.str(60)}   |Lh + pi| < 10^{l10(Lh+pi):.1f}')
lines.append(f'V = {V.str(60)}')
lines.append(f'X_inf(-1/12) = {Xinf.str(60)}')
lines.append(f'2 log 2      = {target.str(60)}')
lines.append(f'|X_inf(-1/12) - log W| < 10^{l10(diff) if diff.contains(0) else float("nan"):.1f}   (contains 0: {diff.contains(0)})')
lines.append(f'width(X_inf) = 10^{l10(arb(0, Xinf.rad())):.1f}; tail(x-series) < 10^{l10(tail(2)):.1f}; tail(Phi) < 10^{l10(tailPhi):.1f}')
print('\n'.join(lines))
os.makedirs(ROOT + '/data/anomalous', exist_ok=True)
if not TEST: open(ROOT + '/data/anomalous/x_inf_m12_certified.txt', 'w').write('\n'.join(lines) + '\n')
