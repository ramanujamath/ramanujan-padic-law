"""thm:L8archlog2 (sec/digits.tex): the log-2 integral as an incoherent Eisenstein coefficient.

(1) The F-conjugate of the CM cycle {P1, sigma P1} (sqrt3 -> -sqrt3, sqrt2 fixed) is mapped by the normalizer
    element tau -> 1/2 - 1/(4 tau) of Gamma_0(4) onto {sigma P2, P2} (equal Hauptmodul values h4 = eta^8/eta(4t)^8).
(2) Local Whittaker functions W_{t,v}(s, Char(L_v)) at v | 2, 3 by counting (I_k = vol(P^{-k}) vol{Q_alpha - t in P^k d^{-1}}),
    for t = 1/2 + b sqrt3 >> 0; only seven t give nonzero local factors at 2 and 3.
(3) Diff(W_alpha, t) via Hilbert symbols, alpha = Q_alpha(1) = (3 - 2 sqrt3)/6; Diff = {(1+sqrt3)} for all seven.
(4) tilde W_t and the sum over t: the integral is a rational multiple of log 2.
"""
import os, sys
from fractions import Fraction as Fr
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
from conjB_L8_archimedean_whittaker_lib import Local, whittaker_coeffs
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

# (1) conjugate cycle
sys.argv = ['lib', '30', '250']
from conjB_L8_archimedean_eichler_lib import hfun, mp, mpf, mpc, sqrt, nstr
import math
def egcd(a, b):
    if b == 0: return (a, 1, 0)
    g, x, y = egcd(b, a % b); return (g, y, x - (a // b) * y)
def red(z):
    best = (z.imag, z)
    for c in range(4, 120, 4):
        for d in range(-300, 301):
            if math.gcd(c, d) != 1: continue
            v = z.imag / abs(c * z + d) ** 2
            if v > best[0] * (1 + mpf(10) ** -20):
                g, x, yv = egcd(d, c); best = (v, (x * z - yv) / (c * z + d))
    return best[1]
h4 = lambda z: hfun(red(z))[0]
t3 = 1j * sqrt(mpf(3) / 2); te = 1j / sqrt(mpf(2))
cP1 = (mpc(mpf(3) / 7, sqrt(mpf(6)) / 14), te); csP1 = (mpc(mpf(-1) / 5, sqrt(mpf(6)) / 10), te / (2 * te + 1))
r2, r3, r6 = sqrt(2), sqrt(3), sqrt(6)
pr('(1) h4 at the F-conjugate cycle of P1 (expected 544+384r2-320r3-224r6, 32+32r2 and 544-384r2-320r3+224r6, 32-32r2):')
pr('   ', nstr(h4(cP1[0]) - (544 + 384 * r2 - 320 * r3 - 224 * r6), 3), nstr(h4(cP1[1]) - (32 + 32 * r2), 3),
   nstr(h4(csP1[0]) - (544 - 384 * r2 - 320 * r3 + 224 * r6), 3), nstr(h4(csP1[1]) - (32 - 32 * r2), 3))
g = lambda z: mpf(1) / 2 - 1 / (4 * z)
pr('    image under tau -> 1/2 - 1/(4tau) vs sigma P2 = (W4 tau3, (te+1)/2):',
   nstr(h4(g(cP1[0])) - h4(-1 / (4 * t3)), 3), nstr(h4(g(cP1[1])) - h4((te + 1) / 2), 3))
pr('    image of the second point vs P2 = (tau3/2, te/2):', nstr(h4(g(csP1[0])) - h4(t3 / 2), 3), nstr(h4(g(csP1[1])) - h4(te / 2), 3))

# (2) local Whittaker functions
L2 = Local(2, 6); L3 = Local(3, 4)
cands = []
for k in range(-27, 28):
    b = Fr(k, 96)
    if 3 * b * b >= Fr(1, 4): continue
    c2, _ = whittaker_coeffs(L2, Fr(1, 2), b, 10)
    c3, _ = whittaker_coeffs(L3, Fr(1, 2), b, 8)
    if any(c2) and any(c3): cands.append((b, c2, c3))
pr('(2) t = 1/2 + b sqrt3 >> 0, b in (1/96)Z, with nonzero local factors at 2 and 3 (coefficients of X^k, X = N(P)^{-s}, without vol(O)):')
for b, c2, c3 in cands: pr('    b =', b, ' W_2:', [str(x) for x in c2[:7]], ' W_3:', [str(x) for x in c3[:4]])

# (3) Diff via Hilbert symbols (x,-2) over F_v; projection formula for v above 2, 3 (one place each)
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
Nalpha = Fr(-1, 12)      # N(alpha), alpha = (3 - 2 sqrt3)/6
pr('(3) chi_2(t/alpha) = (N(t)/N(alpha), -2)_2 (-1 means the prime above 2 is in Diff); 3 splits in E; other primes:')
for b, c2, c3 in cands:
    Nt = Fr(1, 4) - 3 * b * b
    pr('    b =', b, ' N(t) =', Nt, ' chi_2 =', hilbert2(Nt / Nalpha, -2))

# (4) tilde W_t
import math as m_
pr('(4) tilde W_t = 4 * (W*\'_{t,2}/log 2) * W*_{t,3} * prod_{p>=5} W*_{t,p}:')
tot = Fr(0)
for b, c2, c3 in cands:
    dW2 = -Fr(1, 2) * sum(k * c for k, c in enumerate(c2))     # vol(O_2) = 1/2; d/ds X^k = -k log2 X^k
    Wd2 = 8 * dW2                                              # |D_E/D_F|_2^{-1/2} = 8, L(1,chi_2) = 1
    W3 = sum(c3) * Fr(3, 2)                                    # sqrt3 * L(1,chi_3)=3/2 * vol(O_3)=3^{-1/2}
    Nt = Fr(1, 4) - 3 * b * b
    rest = 1
    num = Nt.numerator
    for p in range(5, 200):
        if num % p == 0:
            # p = 11 splits in F and in E/F for these t: rho = ord + 1 at the place dividing t
            k = 0
            while num % p == 0: num //= p; k += 1
            rest *= (k + 1)
    tW = 4 * Wd2 * W3 * rest
    tot += b * tW
    pr('    b =', b, ' W*\'_2/log2 =', Wd2, ' W*_3 =', W3, ' p>=5 factor =', rest, ' tilde W =', tW)
pr('    sum_t b tilde W_t =', tot, '  (the integral is a rational multiple of log 2; see the text for the constant)')
open(os.path.join(here, '..', 'data', 'anomalous', 'outside', 'conjB_L8_archimedean_eisenstein.txt'), 'w').write('\n'.join(out) + '\n')
