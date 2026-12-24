#!/usr/bin/env python3
"""L8 at 1/800 (rem:L8m800whysplit): the ray class characters psi of K = Q(sqrt-2) modulo 24 sqrt-2 that can occur in the cusp
form C = theta_N(-1) - sigma^* theta_N(-1) (psi(-1) = 1, psi trivial on 1 + f inside O_c, psi(5 - 3 sqrt-8) != 1), with their
order, the norm of their conductor, the real quadratic field F for which theta_psi has real multiplication (the field Q(sqrt(2|d'|))
where a_p = 0 for all split p < 400 inert in Q(sqrt d'), d' in {-4, -3, -24}), and their values on U_1.
Usage: python3 seesaw_chars_800.py -> data/anomalous/families/motz/l8_800_seesaw_chars.txt"""
import cypari2, itertools, math, cmath, os
from collections import defaultdict
pari = cypari2.Pari()
pari('K=bnfinit(y^2+2,1); m=idealhnf(K,24*y); bnr=bnrinit(K,m,1); cyc=bnr.cyc;')
cyc = [int(c) for c in pari('cyc')]
def kron(d, p): return int(pari(f'kronecker({d},{p})'))
spl = [int(p) for p in pari('primes(400)') if int(p) > 3 and kron(-8, int(p)) == 1]
def ev(chs, a, b): return float(pari(f'chareval(bnr,{chs},idealhnf(K,{a}+{b}*y))'))
K0 = [(1 + 48 * t, 12 * s) for t in range(2) for s in range(4)]
U1 = [(1, 0), (5, 3), (11, 3), (17, 0), (31, 0), (37, 3), (43, 3), (47, 0)]    # x + y sqrt-8 = x + 2y sqrt-2
out = [f'ray class group of Q(sqrt-2) mod 24 sqrt-2: {cyc}']
byrest = defaultdict(set); n = 0
for ch in itertools.product(*[range(c) for c in cyc]):
    chs = str(list(ch))
    if int(pari(f'charorder(cyc,{chs})')) == 1 or abs(ev(chs, -1, 0)) > 1e-9: continue
    if any(abs(ev(chs, a, b)) > 1e-9 for a, b in K0) or abs(ev(chs, 5, -6)) < 1e-9: continue
    ap = {p: sum(cmath.exp(2j * math.pi * float(pari(f'chareval(bnr,{chs},idealprimedec(K,{p})[{k}])'))) for k in (1, 2)) for p in spl}
    Kp = [dd for dd in (-4, -3, -24) if all(abs(ap[p]) < 1e-9 for p in spl if kron(dd, p) == -1)]
    F = {-4: 'Q(sqrt2)', -3: 'Q(sqrt6)', -24: 'Q(sqrt3)'}[Kp[0]] if len(Kp) == 1 else str(Kp)
    rest = tuple(round(math.cos(2 * math.pi * ev(chs, x, 2 * yy))) for x, yy in U1)
    cn = int(pari(f'idealnorm(K,bnrconductor(bnr,{chs})[1])'))
    out.append(f'  psi = {ch}: order {pari(f"charorder(cyc,{chs})")}, N(conductor) = {cn}, real multiplication by {F}, values on U_1: {rest}')
    byrest[rest].add(F); n += 1
out.append(f'{n} characters; restriction to U_1 -> field: ' + '; '.join(f'{k}: {sorted(v)}' for k, v in byrest.items()))
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../data/anomalous/families/motz/l8_800_seesaw_chars.txt'), 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))
