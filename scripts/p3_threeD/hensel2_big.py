"""Hensel bound at 2 for the five series (an attempt at the Hensel step for the W_2 displayed after Lemma lem:P3bigloc; the bound found does not
reach the computed range, so that W_2 stays a computation).

Phi(y) = M Q_alpha(y) in Z_2^2 (coordinates of u + w sqrt d_F, scaled by M = 8 d_F CC to be integral on L_2) is a quadratic
map Z_2^4 -> Z_2^2 with Jacobian rows M B_alpha(y, e_i).  For every y in L_2 modulo 2^E that is not in 2 L_2, compute
the elementary divisors 2^{e1}, 2^{e2} of the 2 x 4 Jacobian (e1 = min ord of the entries, e1 + e2 = min ord of the 2 x 2
minors).  Prints max e1, max e2 over primitive y.  If max e2 = h, a solution of Phi(y) = M lambda modulo 2^k with k > 2h
lifts to exactly 2^2 solutions modulo 2^(k+1) (Hensel for a map of rank 2), so the counts I_k are constant once k > 2h
(in the units of Phi).
Usage: python3 hensel2_big.py z [E]"""
import sys, os, json
import numpy as np
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
z = sys.argv[1]; E = int(sys.argv[2]) if len(sys.argv) > 2 else 5
import runpy
sys.argv = sys.argv[:1]
Bk = runpy.run_path(os.path.join(HERE, 'bigcm.py'), run_name='lib')['Book'](z)
dF, CC, S1, S2 = Bk.dF, Bk.CC, Bk.S1, Bk.S2
mod = 2**(E + 8)
R = np.arange(2**E, dtype=np.int64)
a, b, c, d = [t.ravel() for t in np.meshgrid(R, R, R, R, indexing='ij')]
prim = ((a % 2) | (b % 2) | (c % 2) | (d % 2)) == 1
basis = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
def mat(a, b, c, d): return [[a, b], [6 * c, d]]
def mul(X, Y): return [[X[i][0] * Y[0][j] + X[i][1] * Y[1][j] for j in range(2)] for i in range(2)]
def Bdet(X, Y): return X[0][0] * Y[1][1] + X[1][1] * Y[0][0] - X[0][1] * Y[1][0] - X[1][0] * Y[0][1]
Y = mat(a, b, c, d)
JY = mul(mul(S1, Y), S2)          # CC * J y
rows = []
for e in basis:
    Ei = mat(*e)
    JE = mul(mul(S1, Ei), S2)
    # B_alpha(y, e) = B(y,e)/2 + (B(Jy,e) + B(y,Je))/(8 d_F) sqrt d_F ; times M = 8 d_F CC:
    u = 4 * dF * CC * Bdet(Y, Ei)                   # M * B(y,e)/2
    w = (Bdet(JY, Ei) + Bdet(Y, JE))                # M * (B(Jy,e)+B(y,Je))/(8 d_F) = CC (B(Jy,e)+B(y,Je)) / CC ... (JY, JE carry CC)
    rows.append((u % mod, w % mod))
def v2(x):
    x = x % mod; o = np.zeros(x.shape, dtype=np.int64); cur = x.copy(); alive = cur != 0; o[~alive] = 99
    for _ in range(E + 8):
        dv = alive & (cur % 2 == 0); o[dv] += 1; cur[dv] //= 2; alive = dv
    return o
ent = np.min(np.stack([v2(r[0]) for r in rows] + [v2(r[1]) for r in rows]), axis=0)
minors = []
for i in range(4):
    for j in range(i + 1, 4):
        minors.append(v2(rows[i][0] * rows[j][1] - rows[j][0] * rows[i][1]))
mn = np.min(np.stack(minors), axis=0)
e1 = ent[prim]; e2 = (mn - ent)[prim]
res = {'z': z, 'E': E, 'max_e1': int(e1.max()), 'max_e2': int(e2.max()), 'ord2_M': int(np.log2(8 * dF * abs(CC) & -(8 * dF * abs(CC))))}
print(json.dumps(res))
with open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD', 'hensel2_big.jsonl'), 'a') as f: f.write(json.dumps(res) + '\n')
