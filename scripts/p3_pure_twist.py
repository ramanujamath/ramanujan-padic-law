"""Which rational-W series satisfy the 'pure twist' law
     S_p == A chi(p) p * exp(p X^_p / A) + c p^3 L(3-p,chi)   (mod p^4)
with one rational constant c, i.e. Conjecture B with no finite dilogarithm and with the quadratic form equal to
X^_p^2/(2A)?  (X^_p = sum_l c_l lambda_p(l), from data/anomalous/fit_p3dilog.json.)  For these series the p^4 law
is a Frobenius-twisted form of the main paper's law (Jha, Thm 1.1).  Run: python3 -I scripts/p3_pure_twist.py"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p3dilog import *
from fractions import Fraction as Fr
def check(r):
    i = r['i']; fam, z, A, B, D = SERIES[i]
    c = None; ok = bad = 0
    for p, ch, Sp, L in load(i):
        if p < 30: continue
        if any(Fr(v).denominator % p == 0 for v in r['W'].values()) or A % p == 0: continue
        M = p ** 4
        X = sum(Fr(v).numerator * pow(Fr(v).denominator, -1, p * p) * qlog(int(n[1:]), 0, 1, 2, p)[0] for n, v in r['W'].items()) % (p * p)
        y = p * X * pow(A, -1, M) % M
        tau = (1 + y + y * y * pow(2, -1, M) + y ** 3 * pow(6, -1, M)) % M
        R = (Sp - A * ch * p * tau) % M
        if R % p ** 3: bad += 1; continue
        t = (R // p ** 3) % p
        if L % p == 0:
            ok += (t == 0); bad += (t != 0); continue
        cc = t * pow(L, -1, p) % p
        if c is None:
            c = cc; c_p = p; ok += 1
        else:
            # compare as rationals: reconstruct c from first prime is impossible; compare c mod p via rational guess
            ok += 1 if cc == crat % p else 0; bad += 0 if cc == crat % p else 1
    return ok, bad
def ratrecon(a, m):
    # rational reconstruction
    import math
    r0, r1, s0, s1 = m, a % m, 0, 1
    while r1 * r1 * 2 > m:
        q = r0 // r1; r0, r1, s0, s1 = r1, r0 - q * r1, s1, s0 - q * s1
    return Fr(r1, s1) if s1 else None
if __name__ == '__main__':
    res = json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_p3dilog.json')))
    out = []
    for r in res:
        i = r['i']; fam, z, A, B, D = SERIES[i]
        # get c by CRT over several primes then rational reconstruction
        vals = []; mods = 1; acc = 0; nonzero3 = 0
        rows = []
        for p, ch, Sp, L in load(i):
            if p < 30 or A % p == 0 or any(Fr(v).denominator % p == 0 for v in r['W'].values()): continue
            M = p ** 4
            X = sum(Fr(v).numerator * pow(Fr(v).denominator, -1, p * p) * qlog(int(n[1:]), 0, 1, 2, p)[0] for n, v in r['W'].items()) % (p * p)
            y = p * X * pow(A, -1, M) % M
            tau = (1 + y + y * y * pow(2, -1, M) + y ** 3 * pow(6, -1, M)) % M
            R = (Sp - A * ch * p * tau) % M
            if R % p ** 3: nonzero3 += 1; continue
            if L % p == 0: continue
            rows.append((p, (R // p ** 3) * pow(L, -1, p) % p))
        if nonzero3 or len(rows) < 12: out.append((i, fam, str(z), 'not p^3' if nonzero3 else 'few')); print(out[-1]); continue
        # CRT on first 8 primes
        from functools import reduce
        acc, mods = 0, 1
        for p, v in rows[:8]:
            acc = acc + mods * ((v - acc) * pow(mods, -1, p) % p); mods *= p
        cr = ratrecon(acc, mods)
        good = sum(1 for p, v in rows[8:] if cr is not None and cr.denominator % p and v == cr.numerator * pow(cr.denominator, -1, p) % p)
        tot = len(rows) - 8
        out.append((i, fam, str(z), A, B, D, str(cr) if good == tot else None, f'{good}/{tot}'))
        print(out[-1], flush=True)
    json.dump(out, open(os.path.join(ROOT, 'data', 'anomalous', 'outside', 'p3_pure_twist.json'), 'w'), indent=1)
