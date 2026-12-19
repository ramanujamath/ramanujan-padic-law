"""Round 20 (agent-M): Leg54 at 1/8748 (SERIES index 61), the truncation defect modulo p^4.
d_p = S_p - (5/p)(17/18) T_p, T_p = sum_{n<p} (18+162n) g_n (-1/8640)^n, g_n = C(2n,n)(3n)!/n!^3.
(a) Good side: T_p == 18 chi_{-15}(p) p + (18/4) p^3 L(3-p,chi_{-15}) mod p^4 (fit; main paper's Theorem 1.1 shape).
(b) Defect: with chi = chi_{-3}(p), X = -(2/5) q_p(2) - (4/5) q_p(3) (q_p mod p^2),
    d_p == chi p^2 X + p^3 [ -(147/5) L(3-p,chi_{-3}) - (5/p)(17/4) L(3-p,chi_{-15})
                            + chi( (2/5) Li2_p(-2) + (8/5) q2 q3 + (2/5) q3^2 ) ]  mod p^4,
    i.e. exactly the S_p law of fit_p3dilog.json minus (5/p)(17/18) times (a).
(c) (rho) for Leg54 = (54,21,729): Phi_0j == G_j + p^2 x^p R (1,3,2) mod p^3 in degrees < 10p, p = 5, 7, 11.
Usage: python3 scripts/leg54_8748_defect_p4.py [--rho]"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from fit_p2 import load, ROOT
from fit_p3log import qlog
from fit_p3dilog import li2
def md(x, M): x = Fr(x); return x.numerator * pow(x.denominator, -1, M) % M
def tab(d): return {int(a.split()[0]): int(a.split()[1]) for a in open(os.path.join(ROOT, 'data', 'lvals', f'odd_{d}.txt')) if a.split()[1] != 'ERR'}
L15 = tab(-15); L3 = tab(-3)
okT = okD = n = 0
for p, ch, S, Lc in load(61):
    if p < 20 or p > 1500 or p not in L15: continue
    n += 1; P = p**4; T = 0; g = 1; wn = 1; w = md(Fr(-1, 8640), P)
    for k in range(p):
        T = (T + (18 + 162 * k) * g * wn) % P
        if k == p - 1: break
        g = g * md(Fr((2*k+2)*(2*k+1)*(3*k+3)*(3*k+2)*(3*k+1), (k+1)**5), P) % P; wn = wn * w % P
    leg = 1 if pow(5, (p - 1) // 2, p) == 1 else -1
    chT = ch * leg                                   # chi_{-15}(p)
    okT += (T - 18 * chT * p - md(Fr(18, 4), P) * p**3 * L15[p]) % P == 0
    assert L3[p] % p == Lc % p
    d = (S - leg * md(Fr(17, 18), P) * T) % P
    q2, q3 = qlog(2, 0, 1, 2, p)[0], qlog(3, 0, 1, 2, p)[0]
    X = (md(Fr(-2, 5), p * p) * q2 + md(Fr(-4, 5), p * p) * q3) % (p * p)
    e = (d - ch * p * p * X) % P
    if e % p**3: continue
    q2, q3 = q2 % p, q3 % p
    c3 = (md(Fr(-147, 5), p) * Lc - leg * md(Fr(17, 4), p) * L15[p]
          + ch * (md(Fr(2, 5), p) * li2(Fr(-2), p) + md(Fr(8, 5), p) * q2 * q3 + md(Fr(2, 5), p) * q3 * q3)) % p
    okD += (e // p**3 - c3) % p == 0
print(f'(a) good side law: {okT}/{n}')
print(f'(b) defect law mod p^4: {okD}/{n}   (primes 20 < p <= 1500)')
if '--rho' in sys.argv:
    from h1_frobenius import frob
    for p in (5, 7, 11):
        M = 10 * p; Phi, G, F = frob(54, 21, 729, p, M); P = p**3
        dd = [[md(Phi[0][j][k] - G[j][k], P) for k in range(M)] for j in range(3)]
        out = [k for k in range(M) if not p <= k < 2 * p and any(dd[j][k] for j in range(3))]
        prop = all((dd[1][k] - 3 * dd[0][k]) % P == 0 and (dd[2][k] - 2 * dd[0][k]) % P == 0 for k in range(p, 2 * p))
        print(f'(c) p={p}: first row == G_j + p^2 x^p R (1,3,2) mod p^3 in degrees < {M}:', not out and prop)
