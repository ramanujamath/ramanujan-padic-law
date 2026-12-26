r"""conj:P3, five (10,3,9) series of class number four: the local term at l = 3 (sec/cycles.tex, thm:P3hfthree).

Checks the orbit-by-orbit 3-adic data of obs:P3hfpadic (data/anomalous/p3_threeD/padic_local_terms.jsonl, the
rows with l = 3, computed by scripts/p3_threeD_padic/local_gz_h4.py) against the count of thm:P3hfthree:
  * each Q_3-orbit of colliding translates has one weight i_3 and one value per unit weight; that value is
    K_z y / p (normalized to y = 1 mod 3), i.e. x = 6y with Tr(alpha_u alpha_zeta) = 2x up to the common constant;
  * i_3 = ord_3(d p^2 - y^2)/2 = a/2, and only the class y = 1 mod 3 (in this normalization) collides;
  * the number of colliding translates with given y (all embeddings) is 2 rho_opt(y) for each pole, with
    rho_opt = rho(k'') for p not dividing y and rho(k'') - rho(k0'') for y = p y0 (non-optimal elements removed);
  * p e_3 = (p/4) * (sum over translates) = K_z Phi*_3(z,p) - p ord_3 W_z.
Prints one line per (z, p) and 'all ok: True'.
"""
import json, os, math
from fractions import Fraction as Fr
from collections import defaultdict
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD', 'padic_local_terms.jsonl')
D = {'-1/108': 7, '1/324': 10, '-1/2700': 19, '-1/24300': 31, '1/39204': 34}
K = {'-1/108': Fr(-2), '1/324': Fr(1), '-1/2700': Fr(-2), '-1/24300': Fr(-2), '1/39204': Fr(1, 2)}
W3 = {'-1/108': Fr(2), '1/324': Fr(1), '-1/2700': Fr(-4), '-1/24300': Fr(6), '1/39204': Fr(-5, 2)}

def chi3(n): return 0 if n % 3 == 0 else (1 if n % 3 == 1 else -1)
def split3(k):
    a = 0
    while k % 3 == 0: k //= 3; a += 1
    return a, k
def rho(n): return sum(chi3(e) for e in range(1, n + 1) if n % e == 0)

def phi3(d, n):
    s = Fr(0)
    for y in range(1, math.isqrt(d * n * n) + 1):
        if y % 3 == 0 or y * y >= d * n * n: continue
        a, kk = split3(d * n * n - y * y)
        s += chi3(y) * y * Fr(a, 2) * rho(kk)
    return s

def rho_opt(d, p, y):
    a, kk = split3(d * p * p - y * y)
    r = rho(kk)
    if y % p == 0:
        a0, k0 = split3(d - (y // p) ** 2); r -= rho(k0)
    return r

ok = True
for line in open(DATA):
    row = json.loads(line)
    if row['l'] != 3: continue
    z, p = row['z'], row['p']; d = D[z]
    count = defaultdict(int); cpole = defaultdict(int); total = Fr(0); good = True
    for o in row['orbits']:
        pole = 'u0' if Fr(o['u0']['weight']) else 'u1'
        w = Fr(o[pole]['weight']); deg = o['deg']; sc = Fr(o['sum_c'])
        total += sc
        per = sc / deg / w                      # value per translate per unit weight
        y = per * p / K[z]                      # per = K_z y / p
        if y.denominator != 1: good = False; continue
        y = int(y)
        a, _ = split3(d * p * p - y * y)
        good &= (y % 3 == 1) and (w == Fr(a, 2))
        count[y] += deg; cpole[(y, pole)] += deg
    # multiplicities 4 rho_opt(y) over all colliding y = 1 mod 3
    for y in range(-math.isqrt(d * p * p), math.isqrt(d * p * p) + 1):
        if y * y >= d * p * p or y % 3 != 1: continue
        a, _ = split3(d * p * p - y * y)
        if a == 0: continue
        good &= count.get(y, 0) == 4 * rho_opt(d, p, y)
        good &= cpole.get((y, 'u0'), 0) == cpole.get((y, 'u1'), 0) == 2 * rho_opt(d, p, y)
    pe3 = p * total / 4
    pred = K[z] * phi3(d, p) - p * W3[z]
    good &= (pe3 == Fr(row['p_e_l'])) and (pe3 == pred)
    print(z, p, 'p e_3 =', pe3, 'K Phi*_3 - p ord_3 W =', pred, 'colliding y:', dict(sorted(count.items())), 'ok' if good else 'FAIL')
    ok &= good
print('all ok:', ok)
