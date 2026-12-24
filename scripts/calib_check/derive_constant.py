"""Referee check of the constant of thm:L8archlog2 (sec/digits.tex), rem:L8archcal, thm:f72arch64 (sec/families.tex)
and prop:P3gamma / obs:P3gammacal (sec/cycles.tex): one normalization for all pairs, no fitted constant.

The normalization (derived in the text, rem:L8archcal):
  * Phi^1 is the lift of [BEYinv, (5.1)].  By [BEYinv, Prop. 4.7, (4.2)] it is half of the sum [BLY, (2.40)]:
    for the input of lem:L8archinput(c), Phi^1_BEY = -2 G_4 = 4 G_2 per point (BLY: -4 G_4 = 8 G_2).
  * [BEYinv, Thm 5.10] for j = 1 and a weakly holomorphic input, with Z^1(W) = Z(W_1) - Z(W_0) [BEYinv, (5.15)]
    and the Cohen operator C_1 = (2 pi i)^{-1}(d/dtau_1 - d/dtau_2), tau_1 the variable of the embedding sigma_0
    at which W_0 = W_alpha is negative:
        avg_{Z(W_alpha)} Phi^1 - avg_{Z(W_alpha^vee)} Phi^1 = -(1/Lambda(0,chi)) sum_m c(-m,mu) sum_{Tr lam = m} (lam - lam') a_lam,
    lam - lam' = sigma_0(lam) - sigma_1(lam), a_lam = (-i)^2 tW_lam log N(p) = -tW_lam log N(p)   [BLY (2.61)].
  * tW_lam = 2^d W*'_{lam,p}/log N(p) prod W*_{lam,v}  [BLY (2.62)], d = 2, with W* of [BLY (2.53)], where the factor
    |D_E/D_F|_v^{-(s+1)/2} is the local norm of the ideal d_F d_{E/F} (so that prod_v of these factors is the
    factor (D_E/D_F)^{(s+1)/2} of Lambda(s+1,chi)); at a place v of F that is the only one above p this is
    |D_E/D_F|_p^{-(s+1)/2}.  Hence at v | 2, 3:  N'_v = |D_E/D_F|_p^{-1/2} L(1,chi_v) vol(O_{F,v}),
    vol self-dual (|D_F|_p^{1/2}), and counts of the lattice with vol(M_2(Z_p)) = 1.
Pairs: P1 = (tau_3, tau_e) on X_0(4)^2 (E = F(sqrt-2), F = Q(sqrt3)), the pair (rho, i/2) of rem:L8archcal (E = F(i)),
the level-6 pair (u_+, i/sqrt2) of thm:f72arch64 (data of scripts/f17672_y0/arch_m64_eisenstein.py), and the two
P3 pairs of prop:P3gamma.  Truth values: G_4 by lem:L8archeichler (recomputed here), X_inf(-1/64) of obs:f72ynum.
Usage: python3 scripts/calib_check/derive_constant.py [dps=70] [terms=300]
Writes data/anomalous/calib_check/derive_constant.txt
"""
import os, sys, math, importlib
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, '..', '..')
sys.path.insert(0, os.path.join(ROOT, 'scripts'))
DPS = sys.argv[1] if len(sys.argv) > 1 else '70'
NT = sys.argv[2] if len(sys.argv) > 2 else '300'
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)

def absp(x, p):
    x = Fr(x); n, d, v = x.numerator, x.denominator, 0
    while n % p == 0: n //= p; v += 1
    while d % p == 0: d //= p; v -= 1
    return Fr(1, p**v) if v >= 0 else Fr(p**(-v))
def sqrtfrac_float(x): return math.sqrt(float(x))
def Nprime(DE, DF, p, kind):
    """N'_v = |D_E/D_F|_p^{-1/2} L(1,chi_v) vol(O_{F,v}) for the single place v | p, p ramified in F (returned as float
    and as an exact pair (rational, power of sqrt p))."""
    L1 = {'inert': Fr(1, 1) / (1 + Fr(1, p)), 'split': Fr(1, 1) / (1 - Fr(1, p)), 'ram': Fr(1)}[kind]
    a = 1 / absp(Fr(DE, DF), p); vol2 = absp(DF, p)        # N'^2 = a * L1^2 * vol2
    return math.sqrt(float(a)) * float(L1) * math.sqrt(float(vol2)), a * L1 * L1 * vol2
def Nliteral(DE, DF, p, kind):
    """the factor of prop:P3gamma as written: |D_E/D_F|_p^{-1} L(1,chi_v) |D_F|_p^{1/2}"""
    L1 = {'inert': 1 / (1 + 1 / p), 'split': 1 / (1 - 1 / p), 'ram': 1.0}[kind]
    return float(1 / absp(Fr(DE, DF), p)) * L1 * math.sqrt(float(absp(DF, p)))

def hil(a, b, p):
    """Hilbert symbol (a,b)_p over Q_p for rationals a, b"""
    def sp(x):
        x = Fr(x); n, d = x.numerator, x.denominator; v = 0
        while n % p == 0: n //= p; v += 1
        while d % p == 0: d //= p; v -= 1
        return v, n * d
    va, ua = sp(a); vb, ub = sp(b)
    if p == 2:
        ua %= 8; ub %= 8
        e = lambda u: ((u - 1) // 2) % 2; w = lambda u: ((u * u - 1) // 8) % 2
        return -1 if (e(ua) * e(ub) + va * w(ub) + vb * w(ua)) % 2 else 1
    leg = lambda u: 1 if pow(u % p, (p - 1) // 2, p) == 1 else -1
    s = (-1) ** ((va * vb * ((p - 1) // 2)) % 2)
    if vb % 2: s *= leg(ua)
    if va % 2: s *= leg(ub)
    return s
def issq(a, p): return pow(a % p, (p - 1) // 2, p) == 1
def ord_split(t0, t1, l, sg, K=30):
    m = l**K; s = next(r for r in range(l) if (r * r - 3) % l == 0)
    for _ in range(10): s = (s - (s * s - 3) * pow(2 * s, -1, m)) % m
    val = (t0.numerator * pow(t0.denominator, -1, m) + sg * s * t1.numerator * pow(t1.denominator, -1, m)) % m
    if val == 0: return K
    k = 0
    while val % l == 0: val //= l; k += 1
    return k

def eisenstein_side(pair, dE, Nalpha, DE, kinds, bden, e2=5, e3=4):
    """sum over lam = 1/2 + b sqrt3 >> 0 of b * tW_lam * log N(p), split by p, in the normalization above.
    E = F(sqrt dE) with dE in Q; uses the counting library of thm:L8archlog2 for the lattice of X_0(4)^2."""
    os.environ['PAIR'] = pair
    import conjB_L8_archimedean_whittaker_lib as W
    W = importlib.reload(W)
    L2 = W.Local(2, e2); L3 = W.Local(3, e3)
    n2 = Nprime(DE, 12, 2, kinds[2]); n3 = Nprime(DE, 12, 3, kinds[3])
    tot = {}; rows = []
    K = int(bden / (2 * math.sqrt(3))) + 1
    for k in range(-K, K + 1):
        b = Fr(k, bden)
        if 3 * b * b >= Fr(1, 4): continue
        c2, _ = W.whittaker_coeffs(L2, Fr(1, 2), b, 2 * e2)
        if not any(c2): continue
        c3, _ = W.whittaker_coeffs(L3, Fr(1, 2), b, 2 * e3)
        if not any(c3): continue
        W2 = sum(c2); W3 = sum(c3)
        d2 = -sum(i * c for i, c in enumerate(c2)); d3 = -sum(i * c for i, c in enumerate(c3))
        Nl = Fr(1, 4) - 3 * b * b; x = Nl / Nalpha
        diff = [p for p in (2, 3) if hil(x, dE, p) == -1]
        rho = Fr(1); num = Nl.numerator
        ls = [l for l in range(5, 400) if num % l == 0 and all(l % q for q in range(2, int(l**0.5) + 1))]
        nal = Nalpha.numerator
        for l in ls + [l for l in range(5, 100) if nal % l == 0 and l not in ls and all(l % q for q in range(2, int(l**0.5) + 1))]:
            if issq(3, l):
                for sg in (1, -1):
                    kl = ord_split(Fr(1, 2), b, l, sg)
                    if issq(dE, l): rho *= kl + 1
                    else:
                        if hil(x, dE, l) == -1 and kl % 2 == 1: diff.append((l, kl))
                        elif kl % 2: rho *= 0
            else:
                kk = 0; nn = num
                while nn % l == 0: nn //= l; kk += 1
                rho *= kk // 2 + 1
        if len(diff) != 1 or rho == 0:
            rows.append((b, diff, 0)); continue
        p0 = diff[0]
        f2 = d2 if p0 == 2 else W2; f3 = d3 if p0 == 3 else W3
        other = Fr(p0[1] + 1, 2) if isinstance(p0, tuple) else 1
        raw = f2 * f3 * other * rho                      # counts only, vol(O_{F,v}) = 1, no N'_v
        key = p0 if not isinstance(p0, tuple) else p0[0]
        rows.append((b, diff, raw))
        tot[key] = tot.get(key, Fr(0)) + b * raw
    return tot, rows, n2, n3

from mpmath import mp, mpf, mpc, sqrt, log, nstr, pi
sys.argv = ['lib', DPS, NT]
import conjB_L8_archimedean_eichler_lib as EL
mp.dps = int(DPS)
def red(z):
    def egcd(a, b):
        if b == 0: return (a, 1, 0)
        g, x, y = egcd(b, a % b); return (g, y, x - (a // b) * y)
    best = (z.imag, z)
    for c in range(4, 120, 4):
        for d in range(-300, 301):
            if math.gcd(c, d) != 1: continue
            v = z.imag / abs(c * z + d) ** 2
            if v > best[0] * (1 + mpf(10) ** -20):
                g, x, yv = egcd(d, c); best = (v, (x * z - yv) / (c * z + d))
    return best[1]
def G4pair(a, b, g=lambda z: z):
    A = red(g(a)); B = red(g(b))
    U, w = (A, B) if A.imag > B.imag else (B, A)
    return EL.G4(U, w)[0].real
W4 = lambda z: -1 / (4 * z); T12 = lambda z: z + mpf(1) / 2

pr('One normalization: avg_{Z(W_alpha)} Phi^1_BEY - avg_{Z(W_alpha^vee)} Phi^1_BEY = (1/Lambda) sum (lam-lam\') tW log N(p),')
pr('  tW = 4 prod_{v|2,3} N\'_v * (raw counts), N\'_v = |D_E/D_F|_p^{-1/2} L(1,chi_v) vol(O_{F,v}); lam - lam\' = 2 b sqrt3,')
pr('  Phi^1_BEY = -2 G_4 = 4 G_2 per point.  So avg G_2(Z_alpha) - avg G_2(Z_alpha^vee) = (2 sqrt3 N\'_2 N\'_3 / Lambda) S_raw.')
pr('')
# ---------------- P1 ----------------
tot, rows, n2, n3 = eisenstein_side('P1', -2, Fr(-1, 12), 2304, {2: 'ram', 3: 'split'}, 96)
Lam = 2
pr('(1) P1 = (tau_3, tau_e), E = Q(sqrt-2, sqrt-6), F = Q(sqrt3), D_E = 2304, D_E/D_F = 192, Lambda(0,chi) =', Lam)
pr('    N\'_2 = |192|_2^{-1/2} * 1 * 1/2 =', n2[0], '   N\'_3 = |192|_3^{-1/2} * 3/2 * 3^{-1/2} =', n3[0])
for b, diff, raw in rows: pr('    b =', b, ' Diff =', diff, ' raw tW =', raw)
Sraw = {p: v for p, v in tot.items() if v}
pr('    S_raw = sum b * raw tW * log N(p) =', ' + '.join(f'({v}) log {p}' for p, v in Sraw.items()))
pr('    (the tilde W of thm:L8archlog2(d) is 4 N\'_2 N\'_3 raw = 24 raw: sum b tW =', 24 * Sraw.get(2, 0), ')')
gam = 2 * math.sqrt(3) * n2[0] * n3[0] / Lam
pr('    predicted avg G_2(Z_alpha) - avg G_2(Z_alpha^vee) = (2 sqrt3 N\'_2N\'_3/Lambda) S_raw =', gam * float(Sraw[2]), '* log 2  =  1/(2 sqrt3) log 2 :', 1 / (2 * math.sqrt(3)))
t3 = 1j * sqrt(mpf(3) / 2); te = 1j / sqrt(mpf(2))
gP1 = G4pair(t3, te); gsP1 = G4pair(-1 / (2 * t3), te / (2 * te + 1), lambda z: W4(T12(z)))
gP2 = G4pair(t3 / 2, te / 2); gsP2 = G4pair(-1 / (4 * t3), (te + 1) / 2, W4)
O1 = gP1 + gsP1; O2 = gP2 + gsP2
avgdiff = (-(O1) / 4) - (-(O2) / 4)            # G_2 = -G_4/2, avg over two points
# exact prediction: 2 sqrt3 * sqrt(N'_2^2 N'_3^2) / Lambda * S_raw
exact_gamma = 2 * sqrt(3) * sqrt(mpf(n2[1].numerator) / n2[1].denominator * mpf(n3[1].numerator) / n3[1].denominator) / Lam
pred = exact_gamma * mpf(Sraw[2].numerator) / Sraw[2].denominator * log(2)
pr('    numerical avg difference (lem:L8archeichler, dps', DPS, ') minus prediction:', nstr(avgdiff - pred, 5))
integral = sqrt(3) / 2 * (O2 - O1)
pr('    integral = 2 sqrt3 * (avg difference); predicted integral = 2 sqrt3 * prediction =', nstr(2 * sqrt(3) * pred, 30), ' = log 2:', nstr(2 * sqrt(3) * pred - log(2), 5))
pr('    numerical integral (sqrt3/2)(O(P2)-O(P1)) - log 2 =', nstr(integral - log(2), 5))
lit = Nliteral(2304, 12, 2, 'ram') * Nliteral(2304, 12, 3, 'split') / Lam
pr('    with the factors of prop:P3gamma read literally (|D_E/D_F|_p^{-1}): N_2N_3/Lambda =', lit, ' vs 2 sqrt3 N\'_2N\'_3/Lambda =', gam, ' ratio', lit / gam)
pr('    (the extra factor is |N(d_{E/F})|_2^{-1/2} = 4: E/F is ramified above 2 with relative discriminant p^4)')
pr('')
# ---------------- calibration pair ----------------
tot, rows, n2, n3 = eisenstein_side('R2', -1, Fr(-13, 48), 144, {2: 'inert', 3: 'inert'}, 192)
Lam = Fr(1, 6)
pr('(2) (rho, i/2), E = F(i) = Q(zeta_12), D_E/D_F = 12, Lambda(0,chi) = 1/6; N\'_2 =', n2[0], ' N\'_3 =', n3[0])
for b, diff, raw in rows: pr('    b =', b, ' Diff =', diff, ' raw tW =', raw)
Sraw = {p: v for p, v in tot.items() if v}
pr('    S_raw =', ' + '.join(f'({v}) log {p}' for p, v in Sraw.items()))
exact_gamma = 2 * sqrt(3) * sqrt(mpf(n2[1].numerator) / n2[1].denominator * mpf(n3[1].numerator) / n3[1].denominator) / (mpf(1) / 6)
predG2 = exact_gamma * sum(mpf(v.numerator) / v.denominator * log(p) for p, v in Sraw.items())
rho = mpc(-mpf(1) / 2, sqrt(mpf(3)) / 2); i2 = mpc(0, mpf(1) / 2); rho2 = mpc(-mpf(1) / 2, 1 / (2 * sqrt(mpf(3))))
g1 = EL.G4(rho, i2)[0].real
A = W4(T12(rho2)); B = W4(T12(i2)); g2 = (EL.G4(A, B) if A.imag > B.imag else EL.G4(B, A))[0].real
pr('    gamma = 2 sqrt3 N\'_2N\'_3/Lambda =', nstr(exact_gamma, 20), '(= 6 sqrt3 = N_2N_3/Lambda of prop:P3gamma, since E/F is unramified)')
pr('    predicted G_2 difference =', nstr(predG2, 30), '; numerical -(G_4(rho,i/2)-G_4(rho\'\',i/2))/2 =', nstr(-(g1 - g2) / 2, 30))
pr('    difference:', nstr(predG2 + (g1 - g2) / 2, 5), ';  sqrt3 (G_4 diff) - log(11/27) =', nstr(sqrt(3) * (g1 - g2) - log(mpf(11) / 27), 5))
pr('')
# ---------------- level 6 pair of thm:f72arch64 ----------------
pr('(3) (u_+, i/sqrt2) on X_0(6)^2 (thm:f72arch64): same E, F, alpha, Lambda = 2, D_E/D_F = 192, so the same N\'_2 = 4, N\'_3 = 3/2.')
pr('    The script scripts/f17672_y0/arch_m64_eisenstein.py uses exactly these factors (W*_2 = 8 * 1/2 * count, W*_3 = 3/2 * count)')
pr('    and the lattice volumes vol(L_2) = 1/2, vol(L_3) = 1/3; its output: sum c(-m,mu) b tW = 8 (all terms log 2).')
txt = open(os.path.join(ROOT, 'data', 'anomalous', 'families', 'f17672_y0', 'arch_m64_eisenstein.txt')).read()
ok = "{2: '8'}" in txt
pr('    data file contains sum = 8:', ok)
pr('    Phi^1_BEY = 4 G^eps per point (lem:f72ginput(b) gives 8 G^eps for the BLY sum); G^eps is +G on Z(W_alpha), -G on Z(W_alpha^vee):')
pr('    8 G^eps = (1/2) * 2 sqrt3 * 8 log 2, so G^eps(tau\', u_+) = sqrt3 log 2 and X_inf(-1/64) = sqrt3 G^eps = 3 log 2 = log W_{-1/64}.')
pr('    (obs:f72ynum: X_inf(-1/64; p_0) = log 8 to 10^{-401}.)')
pr('')
# ---------------- the P3 pairs ----------------
pr('(4) the pairs of prop:P3gamma: gamma = 2 sqrt(d_F) N\'_2 N\'_3 / Lambda against c_z/sqrt(3|D_z|):')
for name, DE, DF, dF, kinds, Lam, cz, Dz in [('-1/12', 144, 12, 3, {2: 'inert', 3: 'inert'}, Fr(1, 6), 36, -4),
                                            ('1/100', 576, 24, 6, {2: 'inert', 3: 'split'}, Fr(1, 3), 72, -8)]:
    a2 = Nprime(DE, DF, 2, kinds[2])[0]; a3 = Nprime(DE, DF, 3, kinds[3])[0]
    g = 2 * math.sqrt(dF) * a2 * a3 / float(Lam)
    lit = Nliteral(DE, DF, 2, kinds[2]) * Nliteral(DE, DF, 3, kinds[3]) / float(Lam)
    pr(f'    z = {name}: gamma = {g:.12f}, c_z/sqrt(3|D_z|) = {cz / math.sqrt(3 * abs(Dz)):.12f}, prop:P3gamma literal = {lit:.12f}')
pr('    For these pairs D_E/D_F = D_F = 4 d_F (E/F unramified), so prod_p |D_E/D_F|_p^{-1/2} = 2 sqrt(d_F) = the weight lam-lam\' per unit of b,')
pr('    and the rule of prop:P3gamma coincides with the normalization above.')
open(os.path.join(ROOT, 'data', 'anomalous', 'calib_check', 'derive_constant.txt'), 'w').write('\n'.join(out) + '\n')
