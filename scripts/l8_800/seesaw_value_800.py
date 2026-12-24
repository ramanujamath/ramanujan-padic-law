#!/usr/bin/env python3
"""L8 at 1/800 (thm:L8m800y0, obs:L8m800seesawnum): the explicit part of the see-saw constant term.
By BEY Thm 5.5 and the bookkeeping of seesaw_gluing_800.py / seesaw_cusp_800.py,
  G_4(Q1) - G_4(Q1') = -(1/2) CT < F_M , [theta_P, G'^+]_1 >,   G' = A_6 theta(tau, L_6) + A_2 theta(tau, +-L_2),
theta(tau, L) the Charollois-Li preimage (CL20 Thm 5.1), whose holomorphic coefficients at exponent b > 0 are
sum_{Lambda} sgn(lambda_0) log|lambda_0/lambda_0'| (lambda_0 normalized by 1 <= |lambda_0/lambda_0'| < eps_L^2) plus (1/kappa_L) Z log eps_L,
and at exponents b <= 0 lie in (1/kappa_L) Z log eps_L.  Pairing with the principal part q^{-1} e_0 of F gives the explicit part
  S = sum_{(alpha,beta) in H_Q1} sum_{a + b = 1, b > 0} (a - b) r_beta(a) c_alpha(b),
r_beta(a) = #{x in P + beta : Q(x) = a}.  Every other term is a multiple of log eps_6 or log eps_2.
We compute S exactly (rational coefficients of logarithms), separately for the Q(sqrt6) and Q(sqrt2) parts, and compare
-(1/2) S with D = G_4(Q1) - G_4(Q1') = v_1 - v_sigma of obs:L8m800 (125 digits, l8_800_four_values.txt).
Usage: python3 seesaw_value_800.py -> data/anomalous/families/motz/l8_800_seesaw_value.txt"""
import math, collections, json, os, importlib.util
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps = 130
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('sc', os.path.join(here, 'seesaw_cusp_800.py')); sc = importlib.util.module_from_spec(spec); spec.loader.exec_module(sc)
base = os.path.join(here, '../../data/anomalous/families/motz/')
G = json.load(open(base + 'l8_800_gluing.json')); H1 = [tuple(h) for h in G['Q1']['H']]
AJ = json.load(open(base + 'l8_800_seesaw_A.json'))
thP = sc.thetaN(96)      # P = 3<1,8> in the basis f1, f2: same coordinates as N(-1)
out = []
v = {}
for line in open(base + 'l8_800_four_values.txt'):
    if line.startswith('v_1 =') or line.startswith('v_sigma ='):
        k, val = line.split('=')[0].strip(), line.split('=')[1].split()[0]; v[k] = mp.mpf(val)
D = v['v_1'] - v['v_sigma']
s6 = mp.sqrt(6); le6 = mp.log(5 + 2 * s6); l5 = mp.log((s6 + 1) / (s6 - 1)); le2 = mp.log(3 + 2 * mp.sqrt(2))
out.append(f'D = G_4(Q1) - G_4(Q1\') = {mp.nstr(D, 60)}')
out.append(f'D - [(4/3) log((s6+1)/(s6-1)) - (2/3) log(5+2 s6)] = {mp.nstr(D - (mp.mpf(4) / 3 * l5 - mp.mpf(2) / 3 * le6), 5)}')
total = {}
for d, M in ((6, 8), (2, 12)):
    L = sc.CL20(d, M); sd = mp.sqrt(d); eps = L.eps[0] + L.eps[1] * sd
    A = {eval(k): {(int(t.split('|')[0]), (int(t.split('|')[1]), int(t.split('|')[2]))): Fr(x) for t, x in r.items()} for k, r in AJ[f'd{d}'].items()}
    # explicit CL20 coefficients for b <= 1 (b96 <= 96): +L preimage uses N(mu) > 0, -L preimage uses N(mu) < 0, b = |N(mu)|/(4 d M)
    cexp = collections.defaultdict(lambda: collections.defaultdict(list))
    NB = 96 * d * M // 24; ef = L.ef
    U = int((ef + 1) * math.sqrt(NB) / 2) + 2; V = int((ef + 1) * math.sqrt(NB) / (2 * math.sqrt(d))) + 2
    for u in range(-U, U + 1):
        for w in range(-V, V + 1):
            n = u * u - d * w * w
            if n == 0 or abs(n) > NB or (24 * n) % (d * M): continue
            a, b = abs(u + w * math.sqrt(d)), abs(u - w * math.sqrt(d))
            if not (1 - 1e-12 <= a / b < ef ** 2 * (1 - 1e-12)): continue
            sg = 1 if u + w * math.sqrt(d) > 0 else -1; s = 1 if n > 0 else -1; b96 = 24 * abs(n) // (d * M)
            m = (u, w)
            for j in range(L.k):          # mu eps^j, j < k, runs over [1, eps_L^2)
                cexp[(s, L.red(m))][b96].append((sg, (u, w), j)); m = L.mul(m, L.eps)
    coef = collections.Counter()      # (u, w, j, sg) -> rational coefficient of sg*(log|mu/mu'| + 2 j log eps)
    for (aa, ab, bc, bd) in H1:
        row = A.get((aa, ab))
        if not row: continue
        for a96, rc in thP[(bc, bd)].items():
            b96 = 96 - a96
            if b96 <= 0: continue
            wgt = Fr(a96 - b96, 96) * rc
            for (s, h), x in row.items():
                for (sg, uw, j) in cexp.get((s, h), {}).get(b96, []): coef[(uw, j, sg)] += wgt * x
    # reduce each log|mu/mu'| to the basis: d=6: log((s6+1)/(s6-1)) for |N| = 160 (prime 5), units otherwise
    S = mp.mpf(0); unit = Fr(0); nonunit = collections.Counter()
    for (uw, j, sg), c in coef.items():
        if c == 0: continue
        u, w = uw; n = abs(u * u - d * w * w); val = mp.log(abs((u + w * sd) / (u - w * sd)))
        S += mp.mpf(c.numerator) / c.denominator * sg * (val + 2 * j * mp.log(eps))
        unit += c * sg * 2 * j
        nonunit[n] += c * sg   # coefficient times log|mu/mu'|
        if d == 6 and n % 5 == 0:
            # exact: |mu/mu'| = eps^t ((s6+1)/(s6-1))^e
            for e in (1, -1):
                t = mp.nint((val - e * l5) / le6)
                if abs(val - e * l5 - t * le6) < mp.mpf(10) ** -100: break
            else: raise AssertionError((uw, val))
            unit += c * sg * int(t); nonunit[('l5',)] += c * sg * e
        elif d == 6:
            t = mp.nint(val / le6); assert abs(val - t * le6) < mp.mpf(10) ** -100; unit += c * sg * int(t)
        else:
            t = mp.nint(val / mp.log(eps)); r = val - t * mp.log(eps)
            if abs(r) < mp.mpf(10) ** -100: unit += c * sg * int(t)
            else: nonunit[('nonunit', n)] += c * sg
    total[d] = S
    nz = {k: v for k, v in nonunit.items() if v != 0 and isinstance(k, tuple)}
    out.append(f'Q(sqrt{d}) part: {sum(1 for c in coef.values() if c)} terms; S_{d} = {mp.nstr(S, 50)}; '
               f'exact form: S_{d} = ' + (f'{nz.get(("l5",), 0)} log((s6+1)/(s6-1)) + {unit} log eps_6' if d == 6 else
                                         f'{unit} log eps_2 (non-unit logarithms: {nz})'))
S6 = total[6]
out.append(f'-(1/2) S_6 = {mp.nstr(-S6 / 2, 50)}')
out.append(f'(D + S_6/2) / log eps_6 = {mp.nstr((D + S6 / 2) / le6, 60)}   [the part carried by log eps, i.e. by the (1/kappa) log eps terms]')
out.append(f'so G^eps(tau_1/800, u_-) = -D/2 = (1/4) S_6 + w log eps_6 with w = {mp.nstr(-(D + S6 / 2) / (2 * le6), 40)}')
open(base + 'l8_800_seesaw_value.txt', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
