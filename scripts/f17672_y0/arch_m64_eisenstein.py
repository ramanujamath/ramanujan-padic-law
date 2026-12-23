"""(17,6,72) at z0 = -1/64: the archimedean value as a difference of conjugate CM cycles (BLY Cor. 5.2),
following thm:L8archlog2 / scripts/conjB_L8_archimedean_eisenstein.py.

Pair: u_+ = i/sqrt6 (fixed by S1 = [[0,1],[-6,0]]) and tau' = i/sqrt2 ~ tau'_{z0} (fixed by S2 = [[0,-3],[6,0]]).
J' z = -S1 z S2 / 6 maps L = {[[x,y],[6u,v]]} into itself, J'^2 = 3, so L is an O_F-module, F = Q(sqrt3).
q(z) = det(z)/2 + sqrt3 B(J'z,z)/12 = (ad-bc)/2 - sqrt3 (3a^2+d^2+6b^2+c^2/2)/12, alpha = q(1) = (3-2sqrt3)/6 (as for L8).
Input F' of lem:f72ginput: c(-1,0)=1, c(-1/2,(3,3))=-2, c(-1/3,(2,2))=c(-1/3,(4,4))=-3, c(-1/6,(1,5))=c(-1/6,(5,1))=6,
coset mu=(b,g) <-> [[0,b/6],[g,0]] + L (so det = m mod 1 on L+mu).
Local Whittaker functions at 2, 3 by counting, as in scripts/conjB_L8_archimedean_whittaker_lib.py.
Usage: python3 scripts/f17672_y0/arch_m64_eisenstein.py [e2] [e3] [step]
(the full scan b in (1/864)Z at (4,2) finds only b in (1/36)Z; (6,3,12) and (5,4,12) confirm stability)
"""
import sys, os
import numpy as np
from fractions import Fraction as Fr
from math import gcd
E2 = int(sys.argv[1]) if len(sys.argv) > 1 else 5
E3 = int(sys.argv[2]) if len(sys.argv) > 2 else 3
STEP = int(sys.argv[3]) if len(sys.argv) > 3 else 1   # scan b in (STEP/864) Z
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, '..', '..')
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
def ordp(n, p):
    n = abs(int(n))
    if n == 0: return 10**9
    k = 0
    while n % p == 0: n //= p; k += 1
    return k
SC = 864   # q(y) * SC has integral components for all cosets (denominators 2 and 12*72)
class Coset:
    def __init__(s, p, e, bmu, gmu):
        s.p, s.e = p, e
        R = np.arange(p**e, dtype=np.int64)
        x, y, u, v = [w.ravel() for w in np.meshgrid(R, R, R, R, indexing='ij')]
        # entries times 6: a6 = 6x, b6 = 6y + b, c6 = 6(6u + g), d6 = 6v
        a6 = 6*x; b6 = 6*y + bmu; c6 = 6*(6*u + gmu); d6 = 6*v
        # q = (ad-bc)/2 - sqrt3 (3a^2+d^2+6b^2+c^2/2)/12 ; with entries/6:
        # (ad-bc)/2 = (a6 d6 - b6 c6)/72 ; (3a^2+d^2+6b^2+c^2/2)/12 = (3a6^2+d6^2+6b6^2+c6^2/2)/432
        s.A = (a6*d6 - b6*c6) * (SC // 72)
        s.B = -(6*a6*a6 + 2*d6*d6 + 12*b6*b6 + c6*c6) * (SC // 864)   # /864 = /(432*2)
        s.n = len(x)
        s.volL = Fr(1, 2) if p == 2 else Fr(1, 3)
        s.dord = 2 if p == 2 else 1
    def ords(s, t0, t1):
        # t0, t1 in (1/SC)Z; SC*(q(y) - t) = (A - SC t0) + sqrt3 (B - SC t1)
        a0 = t0 * SC; b0 = t1 * SC
        assert a0.denominator == 1 and b0.denominator == 1
        p = s.p; K = 31 if p == 2 else 19; mod = p**K
        A = (s.A - int(a0)) % mod; B = (s.B - int(b0)) % mod
        N = (A * A - 3 * (B * B % mod)) % mod
        o = np.zeros(N.shape, dtype=np.int64); cur = N.copy(); alive = cur != 0; o[~alive] = K
        for k in range(K):
            div = alive & (cur % p == 0); o[div] += 1; cur[div] //= p; alive = div
        return o - 2 * ordp(SC, p)
def whitt(C, t0, t1, K):
    o = C.ords(t0, t1); p = C.p
    I = []
    for k in range(K + 1):
        cnt = int(np.sum(o >= k - C.dord))
        I.append(Fr(p)**k * C.volL * Fr(cnt, C.n))
    return [I[0]] + [I[k] - I[k-1] for k in range(1, K + 1)]
INPUT = [(Fr(1), (0, 0), 1), (Fr(1, 2), (3, 3), -2), (Fr(1, 3), (2, 2), -3), (Fr(1, 3), (4, 4), -3),
         (Fr(1, 6), (1, 5), 6), (Fr(1, 6), (5, 1), 6)]
def hilbert2(a, b):
    def split(x):
        x = Fr(x); v = 0; n, d = x.numerator, x.denominator
        while n % 2 == 0: n //= 2; v += 1
        while d % 2 == 0: d //= 2; v -= 1
        return v, (n * d) % 8
    va, ua = split(a); vb, ub = split(b)
    eps = lambda u: ((u - 1) // 2) % 2; om = lambda u: ((u * u - 1) // 8) % 2
    e = eps(ua) * eps(ub) + va * om(ub) + vb * om(ua)
    return -1 if e % 2 else 1
Nalpha = Fr(-1, 12)
def leg(a, p):
    a %= p
    if a == 0: return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1
def sqrt3_mod(p):
    for r in range(p):
        if (r * r - 3) % p == 0: return r
def odd_factor(t0, t1):
    """local factors at p >= 5: list of (p, N(P), value rho_P(0), derivative/log N(P) if rho_P(0)=0)."""
    Nt = t0 * t0 - 3 * t1 * t1
    num = abs(Nt.numerator); den = Nt.denominator
    res = []; ok = True
    for p in range(5, 2000):
        if any(p % q == 0 for q in range(2, int(p**0.5) + 1)): continue
        if den % p == 0: return None    # not integral at p: local factor 0 (lattice self-dual at p)
        if num % p: continue
        if leg(3, p) == 1:   # p splits in F: two primes P, P' with sqrt3 -> r, -r
            r = sqrt3_mod(p)
            for rr in (r, -r):
                # ord_P(t) = ord_p(t0 + rr t1) computed p-adically
                X = Fr(t0) + rr * Fr(t1); k = 0
                tt = t0 * t1.denominator * t0.denominator + 0
                val = (t0 + Fr(rr) * t1)
                # p-adic order of t in the completion: use t0 + t1*s where s = sqrt3 in Z_p (Hensel lift)
                s = rr
                for _ in range(8): s = (s - (s * s - 3) * pow(2 * s, -1, p**12)) % p**12
                z = (t0.numerator * (t1.denominator) + t1.numerator * s * t0.denominator) % p**12
                k = 0
                while z % p == 0 and k < 11: z //= p; k += 1
                chi = leg(-2, p)
                res.append((p, p, k, chi))
        else:                # p inert in F: N(P) = p^2, ord_P(t) = ord_p(t) = ord_p(N t)/2
            k = ordp(num, p) // 2
            chi = 1          # -2 is a square in F_{p^2}
            res.append((p, p * p, k, chi))
    return res
pr(f'(17,6,72) at -1/64: conjugate-cycle difference, BLY Cor. 5.2 bookkeeping (counting mod 2^{E2}, 3^{E3})')
total = {}
details = []
for m, mu, c in INPUT:
    C2 = Coset(2, E2, *mu); C3 = Coset(3, E3, *mu)
    t0 = m / 2
    for k in range(-(260 // STEP) * STEP, 261, STEP):
        t1 = Fr(k, SC)
        if 3 * t1 * t1 >= t0 * t0: continue
        w2 = whitt(C2, t0, t1, 2 * E2); w3 = whitt(C3, t0, t1, 2 * E3)
        if not any(w2) or not any(w3): continue
        of = odd_factor(t0, t1)
        if of is None: continue
        Nt = t0 * t0 - 3 * t1 * t1
        diff = []
        if hilbert2(Nt / Nalpha, -2) == -1: diff.append(2)
        val_odd = 1; dodd = []
        for (p, NP, kk, chi) in of:
            rho = sum(chi**j for j in range(kk + 1))
            if rho == 0:
                diff.append(p); dodd.append((p, NP, Fr(kk + 1, 2)))
            else: val_odd *= rho
        W2val = 8 * Fr(1, 2) * sum(w2)
        W2der = 8 * (-Fr(1, 2)) * sum(kk * cc for kk, cc in enumerate(w2))   # / log 2
        W3 = Fr(3, 2) * sum(w3)
        details.append((m, mu, c, t1, [str(x) for x in w2[:8]], [str(x) for x in w3[:6]], Nt, diff, W2val, W2der, W3, val_odd, dodd))
        if len(diff) != 1: continue
        if diff == [2]:
            tW = 4 * W2der * W3 * val_odd; key = 2
        else:
            p, NP, d = dodd[0]
            tW = 4 * W2val * W3 * val_odd * d; key = NP
        total[key] = total.get(key, Fr(0)) + c * t1 * tW
for d in details:
    m, mu, c, t1, w2, w3, Nt, diff, W2val, W2der, W3, vo, do = d
    pr(f'  m={m} mu={mu} c={c} b={t1}: N(t)={Nt} Diff={diff} W2={w2} W3={w3} W*2={W2val} W*2\'/log2={W2der} W*3={W3} odd={vo} {do}')
pr('  sum over (m,mu,t) of c * b * tilde W_t, by log N(P):', {k: str(v) for k, v in total.items()})
pr('  prediction (L8 bookkeeping, calibration -2): G^eps(tau\'_{z0},u_+) = (sqrt3/8) * sum c b tW log N(P); target sqrt3 log 2, i.e. sum = 8 log 2')
open(os.path.join(ROOT, 'data', 'anomalous', 'families', 'f17672_y0', 'arch_m64_eisenstein.txt'), 'w').write('\n'.join(out) + '\n')
