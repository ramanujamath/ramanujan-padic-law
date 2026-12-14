"""(G3) sign test for 6A and L5 (task F).  For each exact quadratic fit r_p = sum c * b_p(alpha) of data/anomalous/fit_cm.json
(b_p = coefficient of sqrt m in log_p(alpha)/p, as in quad_feature.blog), compute C = 2cBz f(z)/sqrt P(z) mod p through the
x-coordinate identity of p3_modp_xsweep.py and record s with C == s r_p (mod p), next to (P(z)/p), the sign eta_p predicted by
the 6A/L5 analogue of Theorem thm:G3all (chi_fam = 1).  Usage: python3 scripts/families_g3_sign.py PMAX  (cypari2).
Output: data/anomalous/families/g3_sign_6A_L5.json."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p3_modp_xsweep as X
def blog(u, v, w, m, p):
    M = p * p
    if w % p == 0 or (u * u - m * v * v) % p == 0: return None
    def mulq(x, y): return ((x[0] * y[0] + m * x[1] * y[1]) % M, (x[0] * y[1] + x[1] * y[0]) % M)
    r = (1, 0); b = (u % M, v % M); e = p * p - 1
    while e:
        if e & 1: r = mulq(r, b)
        b = mulq(b, b); e >>= 1
    winv = pow(pow(w, p * p - 1, M), -1, M)
    r = (r[0] * winv % M, r[1] * winv % M)
    return ((r[0] - 1) // p % p, r[1] // p % p)
from fractions import Fraction as Fr
pk = X.pk; FAMS = X.FAMS
fq = lambda l, p: ((pow(l, p - 1, p * p) - 1) // p) % p
def leg(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)
ser = []
for r in json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'anomalous', 'fit_cm.json'))):
    fam = next((k for k in ('6A', 'L5') if r['fam'].startswith(k)), None); n, d = r['status'].split('/')
    if fam and n == d: ser.append((fam, r['z'], r['B'], r['D'], r['coef']))
def rp(p, Dd, coef):
    m = Dd // 4 if Dd % 4 == 0 else Dd; tot = 0
    for k, v in coef.items():
        c = Fr(v)
        if c.denominator % p == 0: return None
        cm = c.numerator * pow(c.denominator, -1, p) % p
        u, vv, w = map(int, k.split('[')[1].rstrip(']').split(',')); b = blog(u, vv, w, m, p)
        if b is None: return None
        tot += cm * b[1]
    return tot % p
out = {}
for p in [int(x) for x in pk('primes([7,%d])' % int(sys.argv[1]))]:
    for fam in ('6A', 'L5'):
        a, b, c = FAMS[fam]
        if c % p == 0 or p == 5: continue
        X.build(fam, p, p + 40)
        for f, z, B, Dd, coef in ser:
            if f != fam: continue
            zz = Fr(z); P = 1 - 4 * a * zz + 16 * c * zz * zz
            if any(x.numerator % p == 0 or x.denominator % p == 0 for x in (zz, Fr(B), P)): continue
            pk(f'zz={z}; Hz=subst(Hx,X,Mod(zz,{p}))')
            if pk('Hz==0'): continue
            R = rp(p, Dd, coef)
            if not R: continue
            C = int(pk(f'lift(2*({c})*{B}*zz*subst(Qx,X,Mod(zz,{p}))/Hz)'))
            s = 1 if (C - R) % p == 0 else (-1 if (C + R) % p == 0 else 0)
            m = Dd // 4 if Dd % 4 == 0 else Dd
            out.setdefault(f'{fam} {z}', []).append((p, s, leg(P.numerator * P.denominator, p), leg(m, p), leg(-1, p), leg(2, p), leg(-3, p)))
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'anomalous', 'families', 'g3_sign_6A_L5.json'), 'w'))
tot = sum(len(v) for v in out.values()); agree = sum(1 for v in out.values() for t in v if t[1] == t[2])
neg = sum(1 for v in out.values() for t in v if t[2] < 0)
for k, v in out.items():
    print(k, 'pairs', len(v), 'C == (P(z)/p) r_p at', sum(1 for t in v if t[1] == t[2]), 'eta=-1 at', sum(1 for t in v if t[2] < 0))
print('total', tot, 'agree', agree, 'eta_p = -1 at', neg)
