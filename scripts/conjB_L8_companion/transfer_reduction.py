"""lem:L8alpha, prop:L8transfer, thm:L8Ured, obs:L8Gp in sec/digits.tex (L8; chi = chi_{-4}(p), E = E_{p-3}).
 (1) lem:L8alpha: u_p == u_1 + 8 chi p^2 E (mod p^3), 5 <= p < P1.
 (2) For 5 <= p <= P2 (x-series to degree 6p): tpsi = log q(x^p) - p log q(x) is p-integral; tpsi == -p Gt/(F sqrt(P)^p) (mod p^2)
     (Gt = truncation of the regular part of f_1); with A_k = psi(F tpsi^k): A_0 + theta(F sqrtP A_1) + 1/2 theta(F sqrtP theta(F sqrtP A_2)) == F,
     A_2 == 64 chi p^2 E y/(F P), F sqrtP A_1 + 1/2 F sqrtP theta(F sqrtP A_2) + 1/2 theta(F^2 P A_2) == 16 chi p^2 E F y  (mod p^3).
 (3) (G_p): psi(Gt^2 H^(p-1)) == 64 chi E y H(y) (mod p), 5 <= p < P3.
 (4) prop:L8psi2 mod p^3: F tpsi^2 F(y)P(y)/2 == p^2 [v^2]-truncation below degree p and == 0 from degree 2p on, p = 5,7,11,13.
Usage: python3 transfer_reduction.py [P1 [P2 [P3]]]  (defaults 1000 23 400) -> data/anomalous/outside/conjB_L8_transfer_reduction.txt
"""
import sys, os
from math import comb
import flint
from sympy import primerange, euler
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from t1_uniform import qx_exact
P1 = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
P2 = int(sys.argv[2]) if len(sys.argv) > 2 else 23
P3 = int(sys.argv[3]) if len(sys.argv) > 3 else 400
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
chi_ = lambda p: 1 if p % 4 == 1 else -1
# (1)
n1 = ok1 = 0
for p in primerange(5, P1):
    n1 += 1
    up = sum(comb(p, k) * comb(2 * k, k) * comb(2 * p - 2 * k, p - k) for k in range(p + 1))
    ok1 += (up - 4 - 8 * chi_(p) * p * p * int(euler(p - 3))) % p**3 == 0
say(f'(1) lem:L8alpha, 5 <= p < {P1}: {ok1}/{n1}')
# (2)
S = flint.fmpq_series
n2 = 0; cnt = [0] * 5
for p in primerange(5, P2 + 1):
    n2 += 1; M = 6; K = p * M + 5; flint.ctx.cap = K + 2
    qx, v = qx_exact(K + 10)
    g = S([qx[i + 1] for i in range(K)]).log(); F = S(v[:K]); G = g * F
    psit = S([g[i // p] if i % p == 0 else 0 for i in range(K)]) - p * g
    P = S([1, -48, 512] + [0] * (K - 3)); sP = P.sqrt()
    red = lambda c, md: int(c.p) * pow(int(c.q), -1, md) % md
    integ = all(int(psit[i].q) % p != 0 for i in range(K))
    Gt = S([G[i] if i < p else 0 for i in range(K)])
    cand = -(Gt) * (F * sP**p).inv()
    c_ps = all((red(psit[i], p * p) - p * red(cand[i], p)) % (p * p) == 0 for i in range(K))
    n = M; md = p**3
    th = lambda f: S([i * f[i] for i in range(K)])
    psi_op = lambda f: S([f[p * k] for k in range(n)] + [0] * (K - n))
    A0, A1, A2 = psi_op(F), psi_op(F * psit), psi_op(F * psit * psit)
    eq = lambda a, b: all((red(a[k], md) - red(b[k], md)) % md == 0 for k in range(n))
    chi, E = chi_(p), int(euler(p - 3)); X = S([0, 1] + [0] * (K - 2))
    c0 = eq(A0 + th(F * sP * A1) + th(F * sP * th(F * sP * A2)) / 2, F)
    c2 = eq(A2, 64 * chi * p * p * E * X * (F * P).inv())
    c1 = eq(F * sP * A1 + (F * sP * th(F * sP * A2)) / 2 + th(F * F * P * A2) / 2, 16 * chi * p * p * E * F * X)
    for i, c in enumerate((integ, c_ps, c0, c2, c1)): cnt[i] += bool(c)
say(f'(2) 5 <= p <= {P2}: tpsi integral {cnt[0]}/{n2}, tpsi mod p^2 {cnt[1]}/{n2}, G=1 identity {cnt[2]}/{n2}, A_2 {cnt[3]}/{n2}, A_1 condition {cnt[4]}/{n2}')
# (3)
def Pn(n): return 2 * (2 * n - 1) * (12 * n * n - 12 * n + 4)
def Qn(n): return 128 * (n - 1) * (2 * n - 3) * (2 * n - 1)
def dP(n): return 4 * (12 * n * n - 12 * n + 4) + 2 * (2 * n - 1) * (24 * n - 12)
def dQ(n): return 128 * ((2 * n - 3) * (2 * n - 1) + 2 * (n - 1) * (2 * n - 1) + 2 * (n - 1) * (2 * n - 3))
n3 = ok3 = 0
for p in primerange(5, P3):
    n3 += 1; vv = [1, 8]; vt = [0, 16]
    for k in range(2, p):
        iv = pow(k**3, -1, p)
        vv.append((Pn(k) * vv[-1] - Qn(k) * vv[-2]) * iv % p)
        vt.append(((Pn(k) * vt[-1] - Qn(k) * vt[-2]) - (3 * k * k * vv[k] - dP(k) * vv[k - 1] + dQ(k) * vv[k - 2])) * iv % p)
    H = flint.nmod_poly(vv, p); Gq = flint.nmod_poly(vt, p)
    co = (Gq * Gq * H**(p - 1)).coeffs()
    lhs = flint.nmod_poly([co[p * k] if p * k < len(co) else 0 for k in range(len(co) // p + 2)], p)
    ok3 += lhs == flint.nmod_poly([0, 64 * chi_(p) * int(euler(p - 3)) % p], p) * H
say(f'(3) (G_p), 5 <= p < {P3}: {ok3}/{n3}')
# (4)
ok4 = 0
for p in (5, 7, 11, 13):
    M = 5; K = p * M + 5; flint.ctx.cap = K + 2
    qx, v = qx_exact(K + 10)
    g = S([qx[i + 1] for i in range(K)]).log(); F = S(v[:K]); G = g * F
    psit = S([g[i // p] if i % p == 0 else 0 for i in range(K)]) - p * g
    P = S([1, -48, 512] + [0] * (K - 3))
    Fy = S([F[i // p] if i % p == 0 else 0 for i in range(K)]); Py = S([P[i // p] if i % p == 0 else 0 for i in range(K)])
    X = F * psit * psit * Fy * Py / 2; F2 = G * G / (2 * F); md = p**3
    rd = lambda c: int(c.p) * pow(int(c.q), -1, md) % md
    ok4 += all((rd(X[n]) - p * p * rd(F2[n])) % md == 0 for n in range(p)) and all(rd(X[n]) == 0 for n in range(2 * p, K - 2))
say(f'(4) prop:L8psi2 mod p^3, p in (5,7,11,13): {ok4}/4')
open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'outside', 'conjB_L8_transfer_reduction.txt'), 'w').write('\n'.join(out) + '\n')
