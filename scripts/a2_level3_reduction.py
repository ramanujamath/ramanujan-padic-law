"""Reduction of the four twisted averages to level 3 (lem:level3red).
Claim: with F(u) = sum_Q chi_Delta(Q) G_2^{(6)}(tau_Q, u), F(u_+) = -F(u_-) (W_2 u_- = u_+ and chi_Delta(p_2) = -1), and
F(u_-) = (1/3) sum_Q chi_Delta(Q) G_2^{(3)}(tau_Q, u_-), because u_- is the only point of X_0(6) over the elliptic point
P_{-3} of X_0(3) and the three cosets of Gamma_0(6) in Gamma_0(3) all send u_- to Gamma_0(6) u_-.
So G^eps(tau_z,u_+) = chi_Delta(Q_z) F(u_+) = -(chi_Delta(Q_z)/3) sum_Q chi_Delta(Q) G_2^{(3)}(tau_Q, P_{-3}).
Checked by lattice sums (g3_green_lattice.py), accuracy about 1e-5.
Result (2026-12-19): see data/anomalous/a2_level3_reduction.txt."""
import math, os, runpy
HERE = os.path.dirname(os.path.abspath(__file__))
G = runpy.run_path(os.path.join(HERE, 'g3_green_lattice.py'), run_name='lib')
green = G['green']
def Gx(t1, t2, N):
    v = [green(t1, t2, N, C) for C in (240, 480, 960)]; return v[-1] + (v[-1] - v[-2])/3
up = (3 + 1j*math.sqrt(3))/12; um = (3 + 1j*math.sqrt(3))/6
cases = {'1/900': [(6,0,7,-1),(42,0,1,1),(102,-96,23,-1),(138,-96,17,1)],
         '1/10404': [(6,0,13,-1),(78,0,1,1),(174,-168,41,-1),(246,-168,29,1)],
         '-1/396': [(6,6,7,-1),(42,-6,1,1),(66,66,17,-1),(102,-66,11,1)],
         '-1/1123596': [(6,6,31,-1),(186,-6,1,1),(354,354,89,-1),(534,-354,59,1)]}
for z, forms in cases.items():
    Fp = Fm = H3 = 0.0
    for a, b, c, ch in forms:
        t = (-b + 1j*math.sqrt(4*a*c - b*b))/(2*a)
        Fp += ch*Gx(t, up, 6); Fm += ch*Gx(t, um, 6); H3 += ch*Gx(t, um, 3)
    print(f'z={z}: F(u+)={Fp:.6f}  F(u-)={Fm:.6f}  (1/3)H3(P-3)={H3/3:.6f}  F(u+)/F(u-)={Fp/Fm:.6f}  3F(u-)/H3={3*Fm/H3:.6f}', flush=True)
