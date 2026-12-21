"""Several bases of test sections (random pivot orders); combine the exact solutions by Bezout so that the
coefficients of phi_mu have only 2-power denominators; report the largest 2-power needed."""
import pickle, time, random, sys
from tests import *
import flint
from math import gcd, lcm
CONST = Fr(3, 16)
tg = pickle.load(open(f'/home/claude/work/l8_targets_m{M}.pkl', 'rb'))['targets']
cols = pickle.load(open(f'/home/claude/work/l8_tests_m{M}.pkl', 'rb'))['cols']
p = 2**31-1; n = len(REPS)
keys = [(mu, j) for mu in range(64) for j in range(16) if any(int(vals[mu][j]) for (sc, vals) in tg)]
Tq = flint.fmpq_mat([[flint.fmpq((CONST*tg[i][0]*int(tg[i][1][mu][j])).numerator, (CONST*tg[i][0]*int(tg[i][1][mu][j])).denominator) for (mu, j) in keys] for i in range(n)])
sc = flint.fmpq(scale.numerator, scale.denominator)
def odd2(d):
    a = 0
    while d % 2 == 0: d //= 2; a += 1
    return a, d
random.seed(7)
G = 0; maxa = 0; T0 = time.time(); used = 0
for trial in range(12):
    order = list(range(len(cols))); random.shuffle(order)
    Am = flint.nmod_mat([[int(cols[j][1][i]) % p for j in order] for i in range(n)], p)
    R, rk = Am.rref(); piv = []; r = 0
    for jj in range(len(order)):
        if r < rk and int(R[r, jj]) != 0: piv.append(order[jj]); r += 1
    A0 = flint.fmpq_mat([[int(cols[j][1][i]) for j in piv] for i in range(n)])
    Y = A0.solve(Tq)
    d = 1
    for i in range(n):
        for c_ in range(len(keys)): d = lcm(d, int((Y[i, c_]/sc).q))
    a, u = odd2(d); maxa = max(maxa, a); G = gcd(G, u); used += 1
    print('trial', trial, '2-part 2^%d' % a, 'odd part digits', len(str(u)), 'running gcd of odd parts', G if G < 10**12 else ('digits', len(str(G))), round(time.time()-T0), 's', flush=True)
    if G == 1: break
print('m', M, 'bases used', used, 'gcd of odd parts', G, 'max 2-power 2^%d' % maxa)
