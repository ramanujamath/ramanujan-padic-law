"""Certified unit exponent y for L8 at z = -1/32 (cor:L8yall), by the q-series (the x-series of prop:L8cert has
radius 1/32 and does not reach this point).

Data (lem:famgeom, scripts/l8_arch_constants.py): t = q prod_n (1-q^n)^{e_n}, e_n = 4, -6, -4, 0 for n odd,
n = 2 mod 4, n = 4 mod 8, n = 0 mod 8; u = 1-32t^2, cub = 1-12t+32t^2, x = t cub/u^2, F = u theta t/(t cub),
g = 2 F theta x = 2 (theta t)^2 u h'(t)/(t cub) with h(t) = t cub/u^2, E_j = sum_{n>=1} g_n q^n / n^j.
X_inf(z; p0) = k_z (U - p0/(2 pi y_z)),  U = E2(q_z) + E3(q_z)/(2 pi y_z),  k_z = 2*32*B z/sqrt(P(z)), P = 1-48z+512z^2.
c = 1 and p0 fixed by X_inf(1/64; p0) = -log 2 at tau = sqrt(-6)/4, q_{1/64} = exp(-pi sqrt6/2) (exact).
Claim checked here: x(-q_{1/64}) = -1/32, i.e. tau_{-1/32} = 1/2 + sqrt(-6)/4 (prop:L8m32red), with x monotone on
[-q_{1/64}, 0], so this q is the lift of the segment [-1/32, 0] (the branch of prop:L8arch).
Tails: x and g are holomorphic on |q| < e^{-pi/sqrt2} = 0.108 (poles where u = 0); on |q| = r = 0.06 we bound
|t|, |theta t| from the product and |x|, |g| from the rational expressions, so |x_n|, |g_n| <= M / r^n (Cauchy).
Output: data/anomalous/families/certify_l8_f72/certify_m32.txt
"""
import os, json
from fractions import Fraction as Fr
import cypari2
from flint import arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, '..', '..')
NT = 1500
ctx.prec = 2600
pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9)
pari(f'NT={NT}; P=prod(n=1,NT,(1-q^n+O(q^(NT+1)))^(4*(n%1==0)-10*(n%2==0)+2*(n%4==0)+4*(n%8==0)));')
pari('t=q*P; u=1-32*t^2; cub=1-12*t+32*t^2; xq=t*cub/u^2;')
pari('th(s)=q*deriv(s,q)')
pari('F=u*th(t)/(t*cub); g=2*F*th(xq);')
Xv = [Fr(str(c)) for c in pari('Vec(xq)')]          # x = sum_{n>=1} Xv[n-1] q^n
Gv = [Fr(str(c)) for c in pari('Vec(g)')]           # g = sum_{n>=1} Gv[n-1] q^n
assert len(Xv) >= NT - 5 and len(Gv) >= NT - 5
N = min(len(Xv), len(Gv))
A = lambda f: arb(f.numerator) / arb(f.denominator)

# ---- Cauchy bounds on |q| = r
r = arb(6) / 100
def e_n(n):
    return 4 if n % 2 else (-6 if n % 4 == 2 else (-4 if n % 8 == 4 else 0))
logP = arb(0); Sd = arb(0)
for n in range(1, 4000):
    rn = r ** n; e = e_n(n)
    logP += (e * (1 + rn).log()) if e > 0 else (e * (1 - rn).log())
    Sd += abs(e) * n * rn / (1 - rn)
# remaining factors n >= 4000: |log| <= 6 * 2 r^n, and n r^n tiny
tail = 12 * r ** 4000 / (1 - r) ; logP += tail; Sd += 6 * 4000 * r ** 4000 / (1 - r) ** 2
Tm = r * logP.exp()                 # |t| <= Tm
THm = Tm * (1 + Sd)                 # |theta t| <= THm  (theta t = t (1 - sum e_n n q^n/(1-q^n)))
Tm = arb(Tm.upper()); THm = arb(THm.upper())
umin = 1 - 32 * Tm ** 2; cmin = (1 - 4 * Tm) * (1 - 8 * Tm)   # cub = (1-4t)(1-8t)
assert umin > 0 and cmin > 0
cmax = 1 + 12 * Tm + 32 * Tm ** 2; umax = 1 + 32 * Tm ** 2
Mx = Tm * cmax / umin ** 2
# h'(t) = [ (cub + t cub') u + 4*32 t^2 cub ] / u^3 ,  cub' = -12 + 64 t
hp = ((cmax + Tm * (12 + 64 * Tm)) * umax + 128 * Tm ** 2 * cmax) / umin ** 3
tmin_ratio = None
# lower bound for |t|/r on the circle: |t| >= r * prod |1-q^n|^{e_n} >= r*exp(sum e_n log(1-r^n) for e>0, e log(1+r^n) for e<0)
lo = arb(0)
for n in range(1, 4000):
    rn = r ** n; e = e_n(n)
    lo += (e * (1 - rn).log()) if e > 0 else (e * (1 + rn).log())
Tmin = r * (lo - tail).exp()
Mg = 2 * THm ** 2 * umax * hp / (Tmin * cmin)
Mx = arb(Mx.upper()); Mg = arb(Mg.upper())

def ev(coefs, q, j, M):
    """sum_{n=1}^{N} c_n q^n / n^j  +  enclosure of the tail sum_{n>N} |c_n| |q|^n / n^j <= M (|q|/r)^{N+1}/(1-|q|/r)."""
    s = arb(0); qn = arb(1)
    for n in range(1, N + 1):
        qn = qn * q
        s += A(coefs[n - 1]) * qn / arb(n) ** j
    rho = abs(q) / r
    tb = M * rho ** (N + 1) / (1 - rho)
    return s + arb(0, tb.upper())

def dx(q):                           # x'(q) = sum n x_n q^{n-1}, tail <= M_x sum n (|q|/r)^n / |q|
    s = arb(0); qn = arb(1)
    for n in range(1, N + 1):
        s += n * A(Xv[n - 1]) * qn; qn = qn * q
    rho = abs(q) / r
    tb = Mx * (N + 1) * rho ** N / r / (1 - rho) ** 2
    return s + arb(0, tb.upper())

out = []
pi = arb.pi(); s6 = arb(6).sqrt()
q1 = (-pi * s6 / 2).exp()            # q at tau = sqrt(-6)/4
y1 = s6 / 4
out.append(f'N = {N} terms, r = 0.06: |t| <= {Tm.str(5)}, M_x <= {Mx.str(5)}, M_g <= {Mg.str(5)}, |q_1/64| = {q1.str(10)}')
x1 = ev(Xv, q1, 0, Mx)
out.append(f'x(q_(1/64)) - 1/64 = {(x1 - arb(1) / 64).str(5)}')
qm = -q1
xm = ev(Xv, qm, 0, Mx)
out.append(f'x(-q_(1/64)) + 1/32 = {(xm + arb(1) / 32).str(5)}')
# monotonicity of x on [-q1, 0]: x'(q) > 0 on subintervals
ok = True; K = 200
for k in range(K):
    a = -q1 * k / K; b = -q1 * (k + 1) / K
    I = arb((a + b) / 2, abs(b - a).upper() / 2 + 1e-30)
    if not (dx(I) > 0): ok = False; break
out.append(f'x increasing on [-q_(1/64), 0]: {ok}')
ok2 = True
for k in range(K):
    a = q1 * k / K; b = q1 * (k + 1) / K
    I = arb((a + b) / 2, abs(b - a).upper() / 2 + 1e-30)
    if not (dx(I) > 0): ok2 = False; break
out.append(f'x increasing on [0, q_(1/64)]: {ok2}')
assert ok and ok2

def root_box(q0, target):
    # x(q) = target has a unique root in q0 +- delta (x' > 0 near q0): Krawczyk-type bound with x' bounded below
    f0 = ev(Xv, q0, 0, Mx) - target
    d = abs(f0).upper() * 4
    for _ in range(3):
        I = arb(q0, d)
        dmin = dx(I).lower()
        assert dmin > 0
        nd = abs(f0).upper() / dmin * 2
        if nd <= d: break
        d = nd
    return arb(q0, arb(d).upper())

def Xinf(q, yy, z, B, p0):
    E2 = ev(Gv, q, 2, Mg); E3 = ev(Gv, q, 3, Mg)
    U = E2 + E3 / (2 * pi * yy)
    Pz = 1 - 48 * A(z) + 512 * A(z) ** 2
    kz = 64 * B * A(z) / Pz.sqrt()
    return kz * (U - p0 / (2 * pi * yy))
# p0 from X_inf(1/64) = -log 2 :  X = kz (U - p0/(2 pi y))  =>  p0 = 2 pi y (U - X/kz)
z1 = Fr(1, 64); B1 = 6
q1 = root_box(q1, arb(1) / 64); y1 = -abs(q1).log() / (2 * pi)      # the root itself, not its predicted value
out.append(f'root of x = 1/64: q in {q1.str(5)}')
E2 = ev(Gv, q1, 2, Mg); E3 = ev(Gv, q1, 3, Mg); U1 = E2 + E3 / (2 * pi * y1)
kz1 = 64 * B1 * A(z1) / (1 - 48 * A(z1) + 512 * A(z1) ** 2).sqrt()
p0 = 2 * pi * y1 * (U1 + arb(2).log() / kz1)
out.append(f'p0 = {p0.str(30)} ; p0 - Catalan/2 = {(p0 - arb.const_catalan() / 2).str(5)}')
zm = Fr(-1, 32); Bm = 3
qm = root_box(qm, -arb(1) / 32); ym = -abs(qm).log() / (2 * pi)
out.append(f'root of x = -1/32: q in {qm.str(5)}')
Xm = Xinf(qm, ym, zm, Bm, p0)
s2 = arb(2).sqrt(); L = (1 + s2).log()
bW = L / s2                           # b_inf(W_z) for W_z = (1 - sqrt2)^{-1} (fit_quadsub_all.json, i = 38)
bu = L / s2                           # b_inf(1 + sqrt2)
yv = (Xm - bW) / bu
out.append(f'X_inf(-1/32) = {Xm.str(40)}')
out.append(f'unit exponent at -1/32: y = {yv.str(5)}')
mid = abs(yv); out.append(f'|y| < 10^{float((abs(yv).upper()).log()/arb(10).log()):.1f}')
txt = '\n'.join(out); print(txt)
d = os.path.join(ROOT, 'data/anomalous/families/certify_l8_f72'); os.makedirs(d, exist_ok=True)
open(os.path.join(d, 'certify_m32.txt'), 'w').write(txt + '\n')
