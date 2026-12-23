"""prop:f72unitexp(b) (sec/families.tex): under (Mot) for (17,6,72), if the unit exponent y of a quadratic series is
non-zero, its numerator is divisible by every prime p at which Observation obs:G1ztwistfamhigh checked
kappa L(tau_z) == b_p(W_z) mod p^2 and v_p(b_p(u_m)) = 1.  This script reads the p-adic check
data/anomalous/families/g1z_twisted/padic_17_6_72_K1.json, computes v_p(b_p(u_m)) = v_p(u_m^{p^2-1} - 1) in Z[sqrt m]
(p >= 5, p not dividing m), and prints the count and the size of the product of the admissible primes.
Usage: python3 scripts/f17672_y0/numerator.py  -> data/anomalous/families/f17672_y0/numerator.txt
"""
import os, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, '..', '..')
UNITS = {'1/144': (3, 2, 1), '1/2736': (57, -151, 20), '1/24336': (3, 2, 1), '-1/288': (2, -1, -1), '-1/39168': (17, -4, 1)}
data = json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'families', 'g1z_twisted', 'padic_17_6_72_K1.json')))

def mul(a, b, m, M):
    return ((a[0]*b[0]+m*a[1]*b[1]) % M, (a[0]*b[1]+a[1]*b[0]) % M)

def pw(a, e, m, M):
    r = (1, 0)
    while e:
        if e & 1: r = mul(r, a, m, M)
        a = mul(a, a, m, M); e >>= 1
    return r

def vp_bp(p, m, u0, u1):
    M = p**3
    r = pw((u0 % M, u1 % M), p*p-1, m, M)
    d0, d1 = (r[0]-1) % M, r[1] % M
    v = 3
    for c in (d0, d1):
        if c: v = min(v, next(k for k in range(4) if c % p**(k+1)))
    return v

out = []
for z, (m, u0, u1) in UNITS.items():
    good = []; v2 = []; checked = 0
    for ps, rec in data.items():
        p = int(ps); e = rec['series'].get(z)
        if not isinstance(e, dict) or p >= 1500 or p < 5 or m % p == 0: continue
        if e.get('agree_mod_p_pow', 0) < 2: continue
        checked += 1
        v = vp_bp(p, m, u0, u1)
        (good if v == 1 else v2).append(p)
    lp = sum(math.log10(p) for p in good)
    s = (f'{z:>9}: u_m = {u0}+({u1})sqrt{m}; ordinary pairs checked mod p^2 (5<=p<1500): {checked}; v_p(b_p(u_m)) = 1 at '
         f'{len(good)} of them, product 10^{lp:.1f}; v_p >= 2 at {v2}')
    print(s); out.append(s)
open(os.path.join(ROOT, 'data', 'anomalous', 'families', 'f17672_y0', 'numerator.txt'), 'w').write('\n'.join(out)+'\n')
