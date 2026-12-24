#!/usr/bin/env python3
"""L8 at 1/800 (prop:L8m800seesaw): the coset bookkeeping of the see-saw at the two small CM points Q1, Q1' of X_0(4)^2.
L = {[[a,b],[4c,d]]} in V = M_2(Q), Q = det.  For Q in {Q1, Q1'}: N_Q = L cap U_Q (negative definite), P_Q = L cap U_Q^perp.
We choose bases e1,e2 of N_Q with Q = -3x^2-24y^2 and f1,f2 of P_Q with Q = 3x^2+24y^2, identify N_Q'/N_Q and P_Q'/P_Q with
A = Z/6 x Z/48 ((a,b) <-> a e1/6 + b e2/48), and compute the gluing group H_Q = L/(N_Q+P_Q) in A_N + A_P, the group
H_Q^perp = L'/(N_Q+P_Q) and the projection pi_Q : H_Q^perp -> L'/L = (Z/4)^2.  Then we search sigma in O(A_N) and
tau in the image of O(P) = {(x,y) -> (+-x,+-y)} with (sigma x tau)(H_Q1) = H_Q1'.
Usage: python3 seesaw_gluing_800.py  -> data/anomalous/families/motz/l8_800_gluing.txt (and l8_800_gluing.json)"""
from fractions import Fraction as Fr
from itertools import product
import json, os

def B(x, y):  # bilinear form of det in L-coordinates (a,b,c,d), entry (2,1) = 4c
    return x[0]*y[3] + x[3]*y[0] - 4*x[1]*y[2] - 4*x[2]*y[1]
def Qf(x): return Fr(B(x, x), 2)
def comb(c, vs): return [sum(ci*v[k] for ci, v in zip(c, vs)) for k in range(4)]

def solve(M, b):  # solve M x = b over Q (M square list of rows)
    n = len(M); A = [[Fr(M[i][j]) for j in range(n)] + [Fr(b[i])] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0); A[c], A[p] = A[p], A[c]
        A[c] = [v / A[c][c] for v in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0: A[r] = [vr - A[r][c]*vc for vr, vc in zip(A[r], A[c])]
    return [A[i][n] for i in range(n)]

# the two pairs: (z1, z2) = (a1 + b1 s, a2 + b2 s), s = sqrt(-2); W0 + s W1 = [[z1, -z1 z2],[1, -z2]] in L-coordinates
PAIRS = {'Q1': (Fr(1), Fr(3, 2), Fr(0), Fr(1, 2)), "Q1'": (Fr(-1, 11), Fr(3, 22), Fr(1, 3), Fr(1, 6))}
def plane(a1, b1, a2, b2):
    W0 = [a1, -(a1*a2 - 2*b1*b2), Fr(1, 4), -a2]; W1 = [b1, -(a1*b2 + a2*b1), Fr(0), -b2]
    return W0, W1

R = range(-12, 13)
def in_span(v, W0, W1):  # v in span(W0, W1)?
    # rank test via 2x2 minors of [W0 W1 v]
    M = [W0, W1, v]
    for i in range(4):
        for j in range(i+1, 4):
            for k in range(j+1, 4):
                d = (M[0][i]*(M[1][j]*M[2][k]-M[1][k]*M[2][j]) - M[0][j]*(M[1][i]*M[2][k]-M[1][k]*M[2][i])
                     + M[0][k]*(M[1][i]*M[2][j]-M[1][j]*M[2][i]))
                if d != 0: return False
    return True

def find_basis(cands, q1, q2):
    e1s = [v for v in cands if Qf(v) == q1]; e2s = [v for v in cands if Qf(v) == q2]
    for e1 in e1s:
        for e2 in e2s:
            if B(e1, e2) == 0: return e1, e2
    raise RuntimeError

data = {}
for name, pr in PAIRS.items():
    W0, W1 = plane(*pr)
    vecs = [list(v) for v in product(R, repeat=4) if any(v)]
    Nc = [v for v in vecs if in_span(v, W0, W1)]
    Pc = [v for v in vecs if B(v, W0) == 0 and B(v, W1) == 0]
    e1, e2 = find_basis(Nc, -3, -24); f1, f2 = find_basis(Pc, 3, 24)
    basis = [e1, e2, f1, f2]
    Mrows = [[basis[j][i] for j in range(4)] for i in range(4)]  # columns = basis vectors
    def coords(v):  # v = x1 e1 + x2 e2 + y1 f1 + y2 f2  -> element of A_N + A_P
        x = solve(Mrows, v)
        a = [x[0]*6, x[1]*48, x[2]*6, x[3]*48]
        assert all(t.denominator == 1 for t in a), (v, x)
        return (int(a[0]) % 6, int(a[1]) % 48, int(a[2]) % 6, int(a[3]) % 48)
    # H = image of L
    def gen_group(gens):
        G = {(0, 0, 0, 0)}; frontier = [(0, 0, 0, 0)]
        while frontier:
            new = []
            for g in frontier:
                for h in gens:
                    s = ((g[0]+h[0]) % 6, (g[1]+h[1]) % 48, (g[2]+h[2]) % 6, (g[3]+h[3]) % 48)
                    if s not in G: G.add(s); new.append(s)
            frontier = new
        return G
    std = [[1 if i == j else 0 for i in range(4)] for j in range(4)]
    H = gen_group([coords(v) for v in std])
    # L' basis: (1,0,0,0), (0,1/4,0,0), (0,0,1/4,0), (0,0,0,1); class in L'/L = (4b mod 4, 4c mod 4)
    Ld = [[1, 0, 0, 0], [0, Fr(1, 4), 0, 0], [0, 0, Fr(1, 4), 0], [0, 0, 0, 1]]
    pi = {}
    for k in product(range(4), range(4)):
        v = comb([0, k[0], k[1], 0], Ld)
        c0 = coords(v)
        for h in H:
            s = ((c0[0]+h[0]) % 6, (c0[1]+h[1]) % 48, (c0[2]+h[2]) % 6, (c0[3]+h[3]) % 48)
            assert s not in pi; pi[s] = k
    data[name] = dict(e1=[str(t) for t in e1], e2=[str(t) for t in e2], f1=[str(t) for t in f1], f2=[str(t) for t in f2],
                      H=sorted(H), pi={str(k): v for k, v in pi.items()})
    data[name]['_H'] = H; data[name]['_pi'] = pi

def qN(a, b): return Fr(-a*a, 12) + Fr(-b*b, 96)
def qP(a, b): return Fr(a*a, 12) + Fr(b*b, 96)
def bN(x, y): return (qN((x[0]+y[0]) % 6, (x[1]+y[1]) % 48) - qN(*x) - qN(*y)) % 1

out = []
for name in PAIRS:
    H = data[name]['_H']; d = data[name]
    out.append(f'{name}: N basis e1={d["e1"]}, e2={d["e2"]} (Q=-3,-24); P basis f1={d["f1"]}, f2={d["f2"]} (Q=3,24)')
    out.append(f'  |H| = {len(H)}, |H^perp| = {len(d["_pi"])}; isotropic: {all((qN(h[0],h[1])+qP(h[2],h[3])) % 1 == 0 for h in H)}; '
               f'H cap A_N = {sorted(h for h in H if h[2]==0 and h[3]==0)}, H cap A_P = {sorted(h for h in H if h[0]==0 and h[1]==0)}')
    # projections
    XN = sorted({(h[0], h[1]) for h in H}); XP = sorted({(h[2], h[3]) for h in H})
    out.append(f'  projection of H to A_N: {len(XN)} elements; to A_P: {len(XP)} elements')
    # pi respects q
    ok = all((qN(s[0], s[1]) + qP(s[2], s[3]) + Fr(k[0]*k[1], 4)) % 1 == 0 for s, k in d['_pi'].items())
    out.append(f'  pi_Q : H^perp -> L\'/L respects the quadratic forms (q_L(b,c) = -bc/4): {ok}')

# O(A_N): automorphisms of Z/6 x Z/48 with q = -a^2/12 - b^2/96
elts = [(a, b) for a in range(6) for b in range(48)]
def order(x):
    k = 1
    while ((k*x[0]) % 6, (k*x[1]) % 48) != (0, 0): k += 1
    return k
im1 = [x for x in elts if order(x) == 6 and qN(*x) % 1 == Fr(-1, 12) % 1]
im2 = [x for x in elts if order(x) == 48 and qN(*x) % 1 == Fr(-1, 96) % 1]
OAN = []
for u in im1:
    for w in im2:
        if bN(u, w) != 0: continue
        img = {((a*u[0]+b*w[0]) % 6, (a*u[1]+b*w[1]) % 48) for a in range(6) for b in range(48)}
        if len(img) == 288: OAN.append((u, w))
def app(s, a, b): u, w = s; return ((a*u[0]+b*w[0]) % 6, (a*u[1]+b*w[1]) % 48)
out.append(f'|O(A_N)| = {len(OAN)}')
TAU = [(sx, sy) for sx in (1, -1) for sy in (1, -1)]
H1 = data['Q1']['_H']; H2 = data["Q1'"]['_H']
sols = []
for s in OAN:
    for (sx, sy) in TAU:
        img = {app(s, h[0], h[1]) + ((sx*h[2]) % 6, (sy*h[3]) % 48) for h in H1}
        if img == H2: sols.append((s, (sx, sy)))
out.append(f'number of (sigma, tau) with (sigma x tau)(H_Q1) = H_Q1\': {len(sols)}')
pi1 = data['Q1']['_pi']; pi2 = data["Q1'"]['_pi']
res = []
for s, (sx, sy) in sols:
    # induced map on L'/L
    psi = {}
    okpsi = True
    for x, k in pi1.items():
        y = app(s, x[0], x[1]) + ((sx*x[2]) % 6, (sy*x[3]) % 48)
        k2 = pi2[y]
        if k in psi and psi[k] != k2: okpsi = False
        psi[k] = k2
    # sigma fixed points and whether sigma is +-1
    triv = all(app(s, a, b) == (a, b) for a, b in elts); minus = all(app(s, a, b) == ((-a) % 6, (-b) % 48) for a, b in elts)
    res.append(dict(sigma=s, tau=(sx, sy), psi_well_defined=okpsi, psi=sorted(psi.items()), sigma_trivial=triv, sigma_minus=minus))
for r in res[:8]:
    out.append(f'  sigma: (1,0) -> {r["sigma"][0]}, (0,1) -> {r["sigma"][1]}; tau = {r["tau"]}; psi well defined: {r["psi_well_defined"]};'
               f' sigma = +-1: {r["sigma_trivial"] or r["sigma_minus"]}; psi = {r["psi"]}')
base = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../data/anomalous/families/motz/')
open(base + 'l8_800_gluing.txt', 'w').write('\n'.join(out) + '\n')
js = {n: {k: v for k, v in data[n].items() if not k.startswith('_')} for n in data}
js['sigma_tau'] = [dict(sigma=r['sigma'], tau=r['tau']) for r in res]
json.dump(js, open(base + 'l8_800_gluing.json', 'w'))
print('\n'.join(out))
