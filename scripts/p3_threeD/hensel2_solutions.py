"""Hensel step at 2 for the five h(D_z) = 4 series (sec/cycles.tex, lem:P3bigloc(d)): the bound is taken at the SOLUTIONS only.

Phi(y) = M (Q_alpha(y) - lambda) with M = 8 d_F CC, an integral quadratic map L_2 = Z_2^4 -> Z_2 + Z_2 sqrt(d_F) = O_{F,v}
(Z[sqrt d_F] is 2-maximal for d_F = 7, 10, 19, 31, 34), lambda = n/2 + (y/(2 d_F)) sqrt(d_F).  For every class of
(n mod 2^A, y mod 2^A) with n odd and every vector modulo 2^E with ord_v Phi >= T, compute e2 = second elementary
divisor exponent of the 2 x 4 Jacobian (rows M B_alpha(v, e_i)).  If max e2 = delta and T <= 2(2 delta + 1), then by
Hensel's lemma for a map of rank 2 the push-forward of Haar measure under Phi has constant density on 2^(2 delta+1) O_v,
so the counts I_k are constant for k >= k1 = 2(2 delta + 1) + dord - 2 ord_2(M).
Usage: python3 hensel2_solutions.py z [E A T]   -> one json line, appended to data/anomalous/p3_threeD/hensel2_solutions.jsonl
"""
import sys, os, json, runpy
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
z = sys.argv[1]
E = int(sys.argv[2]) if len(sys.argv) > 2 else 4
A = int(sys.argv[3]) if len(sys.argv) > 3 else 6
T = int(sys.argv[4]) if len(sys.argv) > 4 else 2 * E
sys.argv = sys.argv[:1]
Bk = runpy.run_path(os.path.join(HERE, 'bigcm.py'), run_name='lib')['Book'](z)
dF, CC, S1, S2 = Bk.dF, Bk.CC, Bk.S1, Bk.S2
M = 8 * dF * CC
BIG = 60
MOD = 1 << BIG
R = np.arange(2**E, dtype=np.int64)
a, b, c, d = [t.ravel() for t in np.meshgrid(R, R, R, R, indexing='ij')]
def mat(a, b, c, d): return [[a, b], [6 * c, d]]
def mul(X, Y): return [[X[i][0] * Y[0][j] + X[i][1] * Y[1][j] for j in range(2)] for i in range(2)]
def Bdet(X, Y): return X[0][0] * Y[1][1] + X[1][1] * Y[0][0] - X[0][1] * Y[1][0] - X[1][0] * Y[0][1]
Y = mat(a, b, c, d)
JY = mul(mul(S1, Y), S2)
det = a * d - b * 6 * c
U0 = 4 * dF * CC * det          # M det/2
W0 = 2 * Bdet(JY, Y)            # M * Bdet(JY,Y)/(4 d_F CC)
rows = []
for e in [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]:
    Ei = mat(*e); JE = mul(mul(S1, Ei), S2)
    rows.append((4 * dF * CC * Bdet(Y, Ei), 2 * (Bdet(JY, Ei) + Bdet(JE, Y))))
def v2(x):
    x = np.asarray(x, dtype=np.int64)
    low = x & (-x)
    out = np.full(x.shape, BIG, dtype=np.int64)
    nz = low != 0
    out[nz] = np.log2(np.abs(low[nz]).astype(np.float64)).round().astype(np.int64)
    return out
ent = np.min(np.stack([v2(r[0]) for r in rows] + [v2(r[1]) for r in rows]), axis=0)
mn = np.min(np.stack([v2(rows[i][0] * rows[j][1] - rows[j][0] * rows[i][1]) for i in range(4) for j in range(i + 1, 4)]), axis=0)
e2 = mn - ent
U0i = U0.astype(np.int64); W0i = W0.astype(np.int64)
# t: the power of 2 dividing every coordinate of M Q_alpha, M B_alpha and M lambda (lambda in d^-1), so that Phi/2^t is integral
tvals = [v2(U0i), v2(W0i)] + [v2(r[0]) for r in rows] + [v2(r[1]) for r in rows]
t = int(min(int(x.min()) for x in tvals))
t = min(t, ((4 * dF * CC) & -(4 * dF * CC)).bit_length() - 1, ((4 * CC) & -(4 * CC)).bit_length() - 1)
worst = -1; nsol = 0; nclass = 0
for n in range(1, 2**A, 2):
    for y in range(2**A):
        nclass += 1
        u = U0i - 4 * dF * CC * n; w = W0i - 4 * CC * y
        N = u * u - dF * w * w
        o = v2(N)                       # ord_v Phi (residue degree 1)
        sel = o >= T
        if sel.any():
            nsol += int(sel.sum()); worst = max(worst, int(e2[sel].max()))
dord = 2 if dF % 2 else 3
o2M = (abs(M) & -abs(M)).bit_length() - 1
dl = worst - t                      # Jacobian bound for Phi / 2^t
n0 = 2 * dl + 1
res = dict(z=z, dF=dF, CC=CC, E=E, A=A, T=T, classes=nclass, solutions=nsol, max_e2=worst, t=t, delta=dl, n0=n0,
           hypothesis_ok=bool(worst >= 0 and T <= 2 * (t + n0) and T <= 2 * (E + t) and E > dl), dord=dord, ord2_M=o2M,
           k1=2 * (t + n0) + dord - 2 * o2M)
print(json.dumps(res))
with open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD', 'hensel2_solutions.jsonl'), 'a') as f: f.write(json.dumps(res) + '\n')
