"""Local data for the Bruinier-Li-Yang constant kappa of the log 2 value (prop:L8kappa3, rem:L8kappa2 in sec/digits.tex).
CM pairs on X_0(4): P1 = (tau_3, tau_e) with forms [2,0,3], [2,0,1]; P2 = (tau_3/2, tau_e/2) with forms [8,0,3], [8,0,1].
F = Q(sqrt3), E = Q(sqrt-6, sqrt-2); sqrt3 acts on V = M_2(Q) by z -> s1 z s2 / c, s_i = [[B,2C],[-2A,-B]], c = 8 (P1), 32 (P2).
(a) p = 3: brute-force evaluation of the local integral (reading of [BLY, (3.38)] in scripts/a2_kappa_local_Dz.py) for
    phi = Char(V_3), V_3 = {a,b in Z_3, nu,mu in d^{-1}, nu - mu in O}: F(1)/sqrt3 = 2/3, the target of [BLY, (3.52)] is 4/3,
    so phi_3 = 2 Char(V_3); the same value at n(1+sqrt3), nbar(2-sqrt3), w, m(2+sqrt3) and a random k in SL_2(O_{F_3}).
(b) p = 2: L = {[[x,y],[4u,v]]}; the largest sqrt3-stable sublattice L^- has index 2 and |disc| 64 for both pairs.
Run: python3 scripts/conjB_L8_archimedean_kappa.py"""
import os, sys, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form
from a2_kappa_local_Dz import Fq, F_value, Fr
ok = True
def chk(name, good, info=''):
    global ok
    ok &= bool(good); print(f'{name:66s} {"ok" if good else "FAIL"} {info}')
Fq.m = 3; p = 3
I = (Fq(1), Fq(0), Fq(0), Fq(1))
v = F_value(I, p, 1, 1); tgt = (1-Fr(1, p*p))/(1-Fr(1, p))
chk('(a) p=3: F(1)/sqrt3 = 2/3, target/sqrt3 = 4/3, ratio 2', v == Fr(2, 3) and tgt/v == 2, f'{v}, {tgt}')
A, B, C = Fq(2, 1), Fq(1, 2), Fq(1, -1); D = (Fq(1)+B*C)/A
for name, g in [('n(1+sqrt3)', (Fq(1), Fq(1, 1), Fq(0), Fq(1))), ('nbar(2-sqrt3)', (Fq(1), Fq(0), Fq(2, -1), Fq(1))),
                ('w', (Fq(0), Fq(1), Fq(-1), Fq(0))), ('m(2+sqrt3)', (Fq(2, 1), Fq(0), Fq(0), Fq(2, 1).inv())), ('k', (A, B, C, D))]:
    chk(f'(a) p=3: same value at {name}', F_value(g, p, 1, 1) == v)
def lminus(s1, s2, c, R=16):
    s1 = sp.Matrix(s1); s2 = sp.Matrix(s2)
    tov = lambda z: sp.Matrix([z[0, 0], z[0, 1], z[1, 0], z[1, 1]])
    tom = lambda w: sp.Matrix([[w[0], w[1]], [w[2], w[3]]])
    S = sp.Matrix.hstack(*[tov(s1*tom(sp.eye(4)[:, i])*s2)/c for i in range(4)])
    assert S*S == 3*sp.eye(4)
    BL = sp.diag(1, 1, 4, 1); Sl = BL.inv()*S*BL
    gens = [sp.Matrix(cc) for cc in itertools.product(range(R), repeat=4) if all(t.q == 1 for t in Sl*sp.Matrix(cc))]
    gens += [R*sp.eye(4)[:, i] for i in range(4)]
    H = hermite_normal_form(sp.Matrix.hstack(*gens)); H = H[:, [j for j in range(H.shape[1]) if any(H[i, j] != 0 for i in range(4))]]
    Lm = BL*H
    Qm = sp.Matrix([[0, 0, 0, 1], [0, 0, -1, 0], [0, -1, 0, 0], [1, 0, 0, 0]])
    return abs(H.det()), abs((Lm.T*Qm*Lm).det()), all(t.q == 1 for t in Lm.inv()*S*Lm), Lm.T.tolist()
for name, s1, s2, c in [('P1', [[0, 6], [-4, 0]], [[0, 2], [-4, 0]], 8), ('P2', [[0, 6], [-16, 0]], [[0, 2], [-16, 0]], 32)]:
    i_, d_, st, bas = lminus(s1, s2, c)
    chk(f'(b) p=2, {name}: [L:L^-] = 2, |disc L^-| = 64, sqrt3-stable', (i_, d_, st) == (2, 64, True), f'basis {bas}')
print('ALL OK' if ok else 'SOME CHECK FAILED')
