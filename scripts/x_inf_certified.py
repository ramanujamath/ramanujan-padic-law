"""Certified X_inf(z) (Observation obs:arch) for the 12 series of (10,3,9) with |z|<1/36, and the resulting bounds for
the unit exponent y of the five quadratic series (prop:unitexp). Run from anywhere: it calls gp on x_inf_certified.gp.

V is evaluated in the x-variable, not as a q-series: with L = log q = log x + F1/F0, l = log|x|, and the
integration by parts  E1 = 2 int F0 dx,  E2 = int E1 dL = E1 L - int L dE1,  E3 = int E2 dL = E2 L - E1 L^2/2 + int L^2 F0 dx
(and F1^2 = 2 F0 F2), one gets the branch-free real formulas
  E2 = 2 I01 S1/S0 + 2 I02 - 2 I11,
  E3 = E2 lq - E1 lq^2/2 + (l^2 I01 - 2 l I02 + 2 I03) + 2 (l I11 - I12) + 2 I21,   lq = l + S1/S0 = log|q|,
  V  = E2 + (E3 - p0)/(2 pi y) = E2 - (E3 - p0)/lq,   p0 fixed by V(tau_0)=0 at the conifold x=1/36.
All rational partial sums come from gp with a proven error T (rounding plus tail); the rest is mpmath.iv
(outward-rounded interval arithmetic). p0 is the certified conifold enclosure from p0_conifold_certified.py
(width < 10^-168); it is checked to contain L(chi_{-3},2)/2, which is enclosed here by Euler-Maclaurin.
Agrees with g3_archimedean_green.py (q-series, floating point) to all 80 digits printed."""
import os, subprocess
from fractions import Fraction as Fr
from mpmath import iv, mp
import sympy as sp, re, json, sys
iv.prec = 600
def ivfr(q):                      # rigorous enclosure of a rational
    return iv.mpf(q.numerator) / iv.mpf(q.denominator)
# ---- p0 = L(chi_{-3},2)/2 by Euler-Maclaurin with a rigorous remainder
K, m = 200, 60
f = lambda x: Fr(1, (3*x+1)**2) - Fr(1, (3*x+2)**2)
def fder(n, x):                   # f^{(n)}(x), exact
    return (-1)**n * sp.factorial(n+1) * 3**n * (Fr(1, (3*x+1)**(n+2)) - Fr(1, (3*x+2)**(n+2)))
S = sum(f(k) for k in range(K)) + Fr(1, 3)*(Fr(1, 3*K+1) - Fr(1, 3*K+2)) + f(K)/2
for j in range(1, m+1):
    B = sp.bernoulli(2*j); S -= Fr(int(B.p), int(B.q)) / int(sp.factorial(2*j)) * Fr(fder(2*j-1, K))
# |R_m| <= 2 zeta(2m)/(2 pi)^(2m) * |f^{(2m-1)}(K)|  <=  4/(2*3)^(2m) * |f^{(2m-1)}(K)|   (zeta(2m)<=2, 2pi>6)
Rm = 4 * abs(Fr(fder(2*m-1, K))) / Fr(6)**(2*m)
L2 = ivfr(S) + iv.mpf([-1, 1]) * ivfr(Rm)
# certified p0 from the conifold connection (p0_conifold_certified.py)
_HERE = os.path.dirname(os.path.abspath(__file__)); _J = os.path.dirname(_HERE) + '/data/anomalous/p0_conifold_interval.json'
if not os.path.exists(_J):
    subprocess.run([sys.executable, _HERE + '/p0_conifold_certified.py'], check=True)
_d = json.load(open(_J))
_e = lambda t: iv.mpf(int(t[0])) * iv.mpf(2)**t[1]
p0 = iv.mpf([_e(_d['p0_lo']).a, _e(_d['p0_hi']).b])
assert p0.a <= (L2/2).b and (L2/2).a <= p0.b      # consistent with p0 = L(chi_{-3},2)/2
mp.prec = 600
assert abs(mp.mpf(L2.a) - mp.mpf(1)/9*(mp.psi(1, mp.mpf(1)/3) - mp.psi(1, mp.mpf(2)/3))) < mp.mpf(10)**-150
# ---- read data
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE) + '/'
DATA = ROOT + 'data/anomalous/x_inf_cert_sums.txt'
if not os.path.exists(DATA):
    subprocess.run(['gp', '-q', 'scripts/x_inf_certified.gp'], cwd=ROOT, stdin=subprocess.DEVNULL, check=True)
lines = open(DATA).read().split('\n')
KB = int(lines[0].split()[3]); scale = iv.mpf(2)**KB
recs = []; cur = None
for ln in lines[1:]:
    if not ln: continue
    t = ln.split()
    if t[0] == 'Z': cur = {'z': Fr(int(t[1]), int(t[2]))}; recs.append(cur)
    elif t[0] == 'S': cur['S'] = [int(u) for u in t[1:]]
    elif t[0].startswith('I'): cur[t[0]] = [int(u) for u in t[1:]]
    elif t[0] == 'T': cur['T'] = int(t[1])
def enc(n, T):                    # true sum lies in [n/2^KB, (n+T)/2^KB] widened by T on both sides
    return iv.mpf([n - T, n + T]) / scale
a, b, c = 10, 3, 9
B = {Fr(1,100):16, Fr(1,324):80, Fr(1,900):7, Fr(1,10404):65, Fr(1,39204):9520, Fr(-1,45):7, Fr(-1,108):56,
     Fr(-1,396):40, Fr(-1,2700):1976, Fr(-1,24300):22568, Fr(-1,1123596):36040, Fr(1,54):5}
IDX = {Fr(1,100):12, Fr(1,324):13, Fr(1,900):14, Fr(1,10404):15, Fr(1,39204):16, Fr(-1,45):17, Fr(-1,108):18,
       Fr(-1,396):19, Fr(-1,2700):20, Fr(-1,24300):21, Fr(-1,1123596):22, Fr(1,54):24}
RAT = {r['i']: r for r in json.load(open(ROOT + 'data/anomalous/fit_p3dilog.json'))}
QUAD = {r['i']: r for r in json.load(open(ROOT + 'data/anomalous/fit_quadsub_all.json'))}
x_ = sp.Symbol('x')
def target(i):                    # Im_k log W, as an interval
    if i in RAT:
        return sum((ivfr(Fr(v)) * iv.log(int(k[1:])) for k, v in RAT[i]['W'].items()), iv.mpf(0)), 'Q'
    tot = iv.mpf(0); mm = None
    for key, co in QUAD[i]['terms'].items():
        mm = int(re.search(r'\[(-?\d+)\]', key).group(1)); e = sp.Poly(sp.sympify(key.split('=', 1)[1]), x_)
        r = iv.sqrt(mm)
        ev = lambda s: sum((ivfr(Fr(int(sp.Rational(cf).p), int(sp.Rational(cf).q))) * s**int(d[0]) for d, cf in e.terms()), iv.mpf(0))
        tot += ivfr(Fr(co)) * (iv.log(abs(ev(r))) - iv.log(abs(ev(-r))))
    return tot / (2 * iv.sqrt(mm)), f'Q(sqrt{mm})'
out = []; RES = {}
for R_ in recs:
    z = R_['z']; T = R_['T']
    S0, S1, S2 = (enc(n, T) for n in R_['S'])
    I = [[enc(n, T) for n in R_['I%d' % j]] for j in (1, 2, 3)]
    l = iv.log(ivfr(abs(z)))
    lq = l + S1 / S0
    E1 = 2 * I[0][0]
    E2 = 2 * I[0][0] * S1 / S0 + 2 * I[0][1] - 2 * I[1][0]
    E3 = E2 * lq - E1 * lq**2 / 2 + (l**2 * I[0][0] - 2 * l * I[0][1] + 2 * I[0][2]) + 2 * (l * I[1][0] - I[1][1]) + 2 * I[2][0]
    V = E2 - (E3 - p0) / lq           # = E2 + (E3-p0)/(2 pi y),  y = -lq/(2 pi)
    X = 2 * c * B[z] * ivfr(z) * V / iv.sqrt(ivfr(1 - 4*a*z + 16*c*z*z))
    tg, k = target(IDX[z])
    d = X - tg; RES[z] = (X, tg)
    w = max(abs(d.a), abs(d.b)); wid = X.b - X.a
    out.append((str(z), k, float(mp.log10(mp.mpf(w))), float(mp.log10(mp.mpf(wid)))))
    print(f'{str(z):>12} {k:>12}  |X_inf - Im_k log W| < 10^{float(mp.log10(mp.mpf(w))):.1f}   width(X_inf) 10^{float(mp.log10(mp.mpf(wid))):.1f}   X_inf ~ {mp.nstr(mp.mpf(X.a), 25)}')

# ---- consequences for the unit exponent y of the five quadratic series (prop:unitexp)
# (Arch') with (Mot) at a rational series z0: c = log W_{z0} / X_inf(z0).
cs = [RES[z][1] / RES[z][0] for z in RES if IDX[z] in RAT]
dc = max(max(abs(cc.a - 1), abs(cc.b - 1)) for cc in cs)
cc = cs[0]
print(f'|c-1| < 10^{float(mp.log10(mp.mpf(dc))):.1f} for every rational calibration series')
U = {Fr(-1,45): ('(1-sqrt5)/2', 5, 310), Fr(1,900): ('5-2sqrt6', 6, 298), Fr(1,10404): ('1+sqrt2', 2, 324),
     Fr(-1,396): ('23-4sqrt33', 33, 285), Fr(-1,1123596): ('62423-4692sqrt177', 177, 289)}
uval = {5: (1 - iv.sqrt(5)) / 2, 6: 5 - 2*iv.sqrt(6), 2: 1 + iv.sqrt(2), 33: 23 - 4*iv.sqrt(33), 177: 62423 - 4692*iv.sqrt(177)}
for z, (nm, mm, P) in U.items():
    X, tg = RES[z]
    bu = iv.log(abs(uval[mm])) / iv.sqrt(mm)           # b_inf(u_m), |u u'| = 1
    # y b(u) = (c-1) r b(W) + c (X - r b(W)), for any c with |c-1| <= dc
    ybound = (iv.mpf(dc) * abs(tg) + (1 + iv.mpf(dc)) * abs(X - tg)) / abs(bu)
    yb = mp.mpf(ybound.b)
    print(f'{str(z):>12}  u={nm:<18} |y| < 10^{float(mp.log10(yb)):.1f};  y=0 unless den(y) > 10^{P - float(mp.log10(yb)):.0f}')
