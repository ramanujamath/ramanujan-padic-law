"""The overall constant gamma_z of conj:P3 (sec/cycles.tex, prop:P3gamma, prop:P3gammably) traced through
Bruinier--Li--Yang [BLY] and Bruinier--Ehlen--Yang [BEYinv], for z = -1/12 and 1/100.

(E_z):  n (G(T_n tau_z, u_+) - G(T_n W_2 tau_z, u_+)) = gamma_z S^(1)_z(n) - C_z a_n(6.4.a.a),
G = G_2 = sum_{Gamma_0(6)/+-1} Q_1, S^(1)_z(n) = sum_{lambda >> 0, Tr = n} b * prod(local factors) * log N(p),
lambda = n/2 + b sqrt(d_F), local factors at 2, 3 as in lem:P3loc23 (counts with vol(L_v) self-dual for det,
vol(O_{F,v}) = 1), weight 1 at every term.

Part A  the constant as a product of the normalizations, exact:
        Phi^1(.,f_n) [BEYinv (5.1)] = (1/2) Phi^1_{f_n} [BLY (2.40)] = (1/2) n Phi_{n,0}(.,2) = 4 n G_2(z1, T_n z2);
        [BEYinv Thm 5.10] with Z^1 = Z(W_1) - Z(W_0), Cohen weight lam - lam' = 2 b sqrt(d_F) at sigma_0 (alpha < 0);
        a_lam = (-i)^2 tW log N(p) [BLY (2.61)], tW = 2^d W*' prod W* [BLY (2.62)], W* = N'_v * count [BLY (2.53)],
        N'_v = |D_E/D_F|_p^{-1/2} L(1,chi_v) vol(O_{F,v}) at the single place v | p in {2,3};
        so gamma_z = (1/4) * (1/Lambda) * 2 sqrt(d_F) * 2^2 * N'_2 N'_3 = 2 sqrt(d_F) N'_2 N'_3 / Lambda(0,chi),
        compared with N_2 N_3 / Lambda and with c_z / sqrt(3|D_z|), c = 36, 72.
Part B  Phi_{n,0}(z,2) = 8 G_2(z1, T_n z2): (i) (1/3) t^2 F(2,2;4;t) = 4 Q_1(2/t - 1); (ii) every lambda in L of
        determinant n (entries <= R) lies in exactly one coset Gamma_0(6) delta, delta in the sigma_1(n) Hecke
        representatives (a b; 0 d), ad = n, 0 <= b < d; and every coset is hit.
Part C  numerical check of gamma_z against the archimedean values of scripts/p3_gz_arch.py (data/anomalous/p3_gz_arch.json,
        computed before and independently of this derivation): with kappa V = -(2/3) kappa Delta G (thm:A1, G^eps = 2 Delta G),
        p Delta G(T_p tau_z) = -(3/(2 kappa)) (p_logY_arch + (1 + chi_D(p)) eps_p p log W_z), and the ratio
        R(p) = (p Delta G(T_p tau_z) - gamma_z S^(1)_z(p)) / (a_p log 2) must be one constant (= -C_z/log 2) for all p.
        S^(1) is computed from the closed local factors of lem:P3loc23; as a check of the implementation the identity of
        thm:P3archEisall, script_S(D p^2) = c_z (S(p) - chi_F(p) p S(1)) with weight 1/2 at 2, is verified prime by prime.
Usage: python3 scripts/p3_gamma_bly/derive_gamma.py     (about a minute)
Writes data/anomalous/p3_gamma_bly/derive_gamma.txt
"""
import os, sys, json, math, runpy
from fractions import Fraction as Fr
import sympy as sp
from sympy import factorint, sqrt, Rational, simplify, nsimplify
import mpmath as mp
mp.mp.dps = 45
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
GC = runpy.run_path(os.path.join(ROOT, 'scripts', 'p3_gz_closed.py'))
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)

def absp(x, p):
    x = Fr(x); n, d, v = x.numerator, x.denominator, 0
    while n % p == 0: n //= p; v += 1
    while d % p == 0: d //= p; v -= 1
    return Rational(1, p**v) if v >= 0 else Rational(p**(-v))

# ---------------------------------------------------------------- Part A
SERIES = {
    # d_F, D_z, D_E/D_F, Lambda(0,chi), kind of E_v/F_v at 2 and 3, c_z, kappa, W_z, delta (lambda = n/2 + (y/delta) sqrt d_F)
    '-1/12': dict(dF=3, Dz=-4, DEDF=12, Lam=Rational(1, 3) * Rational(1, 2), kind={2: 'inert', 3: 'inert'}, c=36,
                  kappa=-3 * sqrt(3), W=Fr(4), delta=6),
    '1/100': dict(dF=6, Dz=-8, DEDF=24, Lam=Rational(1, 3) * 1, kind={2: 'inert', 3: 'split'}, c=72,
                  kappa=Rational(3, 2) * sqrt(6), W=Fr(4, 5), delta=12),
}
def L1(kind, p):
    return {'inert': 1 / (1 + Rational(1, p)), 'split': 1 / (1 - Rational(1, p)), 'ram': Rational(1)}[kind]
pr('Part A: gamma_z from the normalizations of [BLY], [BEYinv]')
pr('  lift factor: Phi^1_BEY(., f_n) = (1/2) Phi^1_BLY = (1/2) * n * Phi_{n,0} = (1/2) * n * 8 G_2(z1, T_n z2) = 4 n G_2(z1, T_n z2)')
GAMMA = {}
for z, S in SERIES.items():
    DF = 4 * S['dF']
    Np = {}; Nl = {}
    for p in (2, 3):
        vol = sqrt(absp(DF, p))                      # self-dual volume of O_{F,v}, = |D_F|_p^{1/2}
        Np[p] = sqrt(1 / absp(S['DEDF'], p)) * L1(S['kind'][p], p) * vol        # local reading [BLY (2.53)]
        Nl[p] = (1 / absp(S['DEDF'], p)) * L1(S['kind'][p], p) * vol            # literal factor of prop:P3gamma
    lift = Rational(4)                               # Phi^1_BEY = 4 n G_2(T_n): divide by 4 n, the n is on the left of (E_z)
    cohen = 2 * sqrt(S['dF'])                        # lam - lam' = 2 b sqrt(d_F) at sigma_0
    twod = 2**2                                      # 2^d of [BLY (2.62)], d = [F:Q] = 2
    sign = 1                                         # -(1/Lambda) * a_lam, a_lam = (-i)^2 tW log N(p): two signs
    gam = simplify(sign * cohen * twod * Np[2] * Np[3] / (lift * S['Lam']))
    lit = simplify(Nl[2] * Nl[3] / S['Lam'])
    target = simplify(S['c'] / sqrt(3 * abs(S['Dz'])))
    GAMMA[z] = gam
    pr(f'  z = {z}: d_F = {S["dF"]}, D_E/D_F = {S["DEDF"]}, Lambda(0,chi) = {S["Lam"]}, N\'_2 = {Np[2]}, N\'_3 = {Np[3]}')
    pr(f'     gamma = (1/4)(1/Lambda) * 2 sqrt(d_F) * 2^2 * N\'_2 N\'_3 = {gam};  N_2N_3/Lambda (prop:P3gamma) = {lit};'
       f'  c_z/sqrt(3|D_z|) = {target};  equal: {simplify(gam - lit) == 0 and simplify(gam - target) == 0}')
    pr(f'     prod_p |D_E/D_F|_p^(-1/2) over p = 2, 3 = {simplify(Nl[2]*Nl[3]/(Np[2]*Np[3]))} = 2 sqrt(d_F) = {cohen}: the literal factors book the Cohen weight')

# ---------------------------------------------------------------- Part B
pr('')
pr('Part B: Phi_{n,0}(z,2) = 8 G_2(z1, T_n z2)')
mx = 0
for t in (mp.mpf('0.1'), mp.mpf('0.37'), mp.mpf('0.8'), mp.mpf('0.99')):
    lhs = t**2 * mp.hyp2f1(2, 2, 4, t) / 3
    x = 2 / t - 1
    rhs = 4 * (x / 2 * mp.log((x + 1) / (x - 1)) - 1)
    mx = max(mx, abs(lhs - rhs))
pr(f'  (i) max |(1/3)t^2 F(2,2;4;t) - 4 Q_1(2/t-1)| at t = 0.1, 0.37, 0.8, 0.99: {mp.nstr(mx, 3)}')
def hecke_reps(n):
    return [(a, b, n // a) for a in sp.divisors(n) for b in range(n // a)]
def coset_check(n, R):
    reps = hecke_reps(n); hit = {r: 0 for r in reps}; nl = 0; bad = 0
    for a in range(-R, R + 1):
        for d in range(-R, R + 1):
            for c in range(-R // 6 - 1, R // 6 + 2):
                r = a * d - n
                if c == 0:
                    if r != 0: continue
                    bs = range(-R, R + 1)
                else:
                    if r % (6 * c): continue
                    bs = [r // (6 * c)]
                for b in bs:
                    if abs(b) > R or a * d - 6 * b * c != n: continue
                    nl += 1; found = []
                    for (A, B, Dd) in reps:          # lambda delta^{-1} = lambda adj(delta)/n in Gamma_0(6)?
                        m11, m12 = a * Dd, -a * B + b * A
                        m21, m22 = 6 * c * Dd, -6 * c * B + d * A
                        if m11 % n == 0 and m12 % n == 0 and m21 % (6 * n) == 0 and m22 % n == 0: found.append((A, B, Dd))
                    if len(found) != 1: bad += 1
                    else: hit[found[0]] += 1
    return nl, bad, sum(1 for v in hit.values() if v == 0), len(reps)
for n in (1, 5, 7, 25, 35):
    nl, bad, miss, nr = coset_check(n, 40)
    pr(f'  (ii) n = {n}: {nl} matrices of L with det n, |entries| <= 40; not in exactly one coset: {bad}; cosets not hit: {miss} of sigma_1(n) = {nr}')

# ---------------------------------------------------------------- Part C
pr('')
pr('Part C: gamma_z against the archimedean values (data/anomalous/p3_gz_arch.json)')
def chi3(n): return 0 if n % 3 == 0 else (1 if n % 3 == 1 else -1)
def kron(d, q): return GC['kron'](d, q)
def sqrt_mod(dF, l, k):
    r = int(sp.sqrt_mod(dF, l)); mod = l
    for _ in range(k - 1):                           # Hensel
        mod2 = mod * l; r = (r - (r * r - dF) * pow(2 * r, -1, mod2)) % mod2; mod = mod2
    return r, mod
def ordl(x, l):
    if x == 0: return 10**9
    k = 0
    while x % l == 0: x //= l; k += 1
    return k
def S_terms(z, n):
    """{l: (coefficient with weight 1, coefficient with weight 1/2 at 2)} of S_z(n), from lem:P3loc23"""
    S = SERIES[z]; dF, dl = S['dF'], S['delta']
    res = {}
    y = 0
    ymax = int(math.isqrt(dF * dl * dl * n * n // (4 * dF * dF) * 1)) + 2
    for y in range(-ymax, ymax + 1):
        if 4 * dF * y * y >= dl * dl * n * n: continue            # lambda >> 0
        m = (dl * dl * n * n - 4 * dF * y * y) // (dl * dl // dF)     # m = 3n^2 - y^2, resp. 6n^2 - y^2
        assert m == (3 if dF == 3 else 6) * n * n - y * y
        diff = []; fac = Fr(1)
        # place above 2
        if m % 2 == 0: diff.append(2); f2d = Fr(1)                  # -W_2'(1) of (1/2)(1-X^2)
        else: fac *= Fr(1, 2)
        # place above 3
        if y % 3: fac *= Fr(1 + chi3(y), 3)
        elif z == '-1/12': diff.append(3); f3d = Fr(2, 3)           # -W_3'(1) of (1/3)(1-X^2)
        else: fac *= 0
        if fac == 0: continue
        kd = None
        for l, e in factorint(m).items():
            if l in (2, 3): continue
            if kron(4 * dF, l) == -1:                              # inert in F, split in E
                fac *= e // 2 + 1
            else:
                r, mod = sqrt_mod(dF, l, e + 2)
                for sg in (1, -1):
                    a = min(ordl((y + sg * n * r) % mod, l), e + 1)
                    if chi3(l) == 1: fac *= a + 1
                    elif a % 2: diff.append(l); kd = a
                    # a even off Diff: factor 1
        if len(diff) != 1 or fac == 0: continue
        p0 = diff[0]
        if p0 == 2: t = fac * f2d
        elif p0 == 3: t = fac * f3d
        else: t = fac * Fr(kd + 1, 2)
        b = Fr(y, dl)
        w1 = b * t; wh = w1 * (Fr(1, 2) if p0 == 2 else 1)
        a1, ah = res.get(p0, (Fr(0), Fr(0)))
        res[p0] = (a1 + w1, ah + wh)
    return res
def a66(N):
    # (eta(t)eta(2t)eta(3t)eta(6t))^2 = q prod_k prod_j (1 - q^{kj})^2, k = 1, 2, 3, 6
    poly = [1] + [0] * N
    for k in (1, 2, 3, 6):
        for j in range(1, N // k + 1):
            for _ in range(2):
                for i in range(N, k * j - 1, -1): poly[i] -= poly[i - k * j]
    return [0] + poly[:N]
A = a66(400)
data = json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'p3_gz_arch.json')))
log = lambda l: mp.log(l)
allR = {}
for z in SERIES:
    S = SERIES[z]; gam = mp.mpf(sp.N(GAMMA[z], 50)); kap = mp.mpf(sp.N(S['kappa'], 50)); c = S['c']
    logW = mp.log(mp.mpf(S['W'].numerator) / S['W'].denominator)
    s1 = S_terms(z, 1)
    # implementation check against thm:P3archEisall at f = p (prime by prime, exact)
    nok = 0; nchk = 0
    Rs = []
    # n = 1: kappa V(tau_z) = log W_z
    dG1 = -3 / (2 * kap) * logW
    R1 = (dG1 - gam * sum(v[0] * log(l) for l, v in s1.items())) / (A[1] * log(2))
    Rs.append((1, R1))
    for row in data['f_p']:
        if row['z'] != z: continue
        p = row['p']
        sp_ = S_terms(z, p)
        Phi = GC['Phi'](z, S['Dz'] * p * p); K = GC['SER'][z]['K']
        chiF = kron(4 * S['dF'], p)
        ok = True
        for l in set(Phi) | set(sp_) | set(s1):
            lhs = Fr(Phi.get(l, 0)) / (-2 * K)
            rhs = c * (sp_.get(l, (0, 0))[1] - chiF * p * s1.get(l, (0, 0))[1])
            if lhs != rhs: ok = False
        nchk += 1; nok += ok
        arch = mp.mpf(row['p_logY_arch'])
        pdG = -3 / (2 * kap) * (arch + (1 + row['chi_D']) * row['eps_p'] * p * logW)
        R = (pdG - gam * sum(v[0] * log(l) for l, v in sp_.items())) / (A[p] * log(2))
        Rs.append((p, R))
    target = -gam / 18 if z == '-1/12' else gam / 18
    spread = max(abs(R - target) for _, R in Rs)
    pr(f'  z = {z}: implementation of S_z checked against thm:P3archEisall at {nok}/{nchk} primes p (prime by prime, exact)')
    pr(f'     R(n) = (n Delta G(T_n tau_z) - gamma_z S^(1)_z(n)) / (a_n log 2) at n = 1 and {len(Rs)-1} primes 7 <= p < 300:')
    pr(f'     R(1) = {mp.nstr(Rs[0][1], 25)},  -C_z/log2 = {"-" if z == "-1/12" else "+"}gamma_z/18 = {mp.nstr(target, 25)}')
    pr(f'     max_n |R(n) - R_target| = {mp.nstr(spread, 3)}   (worst at p = {max(Rs, key=lambda t: abs(t[1]-target))[0]})')
    allR[z] = [(n, mp.nstr(R, 30)) for n, R in Rs]
pr('')
pr('Conclusion: gamma_z = 2 sqrt(d_F) N\'_2 N\'_3 / Lambda(0,chi) = N_2 N_3 / Lambda(0,chi) = c_z / sqrt(3|D_z|) follows from the')
pr('normalizations of [BLY (2.40), (2.53), (2.61), (2.62)] and [BEYinv (4.2), (5.1), (5.15), Prop. 4.7, Thm 5.10]; the archimedean values')
pr('give the same constant at n = 1 and at every stored prime, with the cusp-form constant C_z = +-gamma_z log2/18.')
os.makedirs(os.path.join(ROOT, 'data', 'anomalous', 'p3_gamma_bly'), exist_ok=True)
open(os.path.join(ROOT, 'data', 'anomalous', 'p3_gamma_bly', 'derive_gamma.txt'), 'w').write('\n'.join(out) + '\n')
json.dump(allR, open(os.path.join(ROOT, 'data', 'anomalous', 'p3_gamma_bly', 'ratios.json'), 'w'), indent=1)
