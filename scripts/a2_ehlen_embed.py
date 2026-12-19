"""Check that N_Delta(-1) = |Delta|(x^2+3xy+3y^2) is lambda^perp(-1) in the Gamma_0(M) lattice
L_M = {(a,b,c)}, Q = ac - M b^2, M = -3*Delta, for the four quadratic series of (10,3,9).
(The lambda were found by a brute-force search over small (a,b,c).)"""
from cypari2 import Pari
pari = Pari()
def B(x, y, M): return -2*M*x[1]*y[1] + x[0]*y[2] + x[2]*y[0]
def perp_red(lam, M):
    a, b, c = lam
    K = pari.matkerint(pari.matrix(1, 3, [c, -2*M*b, a]))
    v1 = [int(K[i, 0]) for i in range(3)]; v2 = [int(K[i, 1]) for i in range(3)]
    G = [[-B(v1, v1, M), -B(v1, v2, M)], [-B(v2, v1, M), -B(v2, v2, M)]]
    return tuple(int(t) for t in pari.Vec(pari.qfbred(pari.Qfb(G[0][0]//2, G[0][1], G[1][1]//2))))
for D, lam in [(-8, (-38, -5, -16)), (-24, (-114, -5, -16)), (-11, (-38, -5, -22)), (-59, (-118, -5, -38))]:
    k, M = -D, -3*D
    a, b, c = lam
    tgt = tuple(int(t) for t in pari.Vec(pari.qfbred(pari.Qfb(k, 3*k, 3*k))))
    got = perp_red(lam, M)
    print(f"Delta={D}: M={M}, lambda={lam}, Q(lambda)={a*c-M*b*b}, perp(-1) reduced={got}, target={tgt}, match={got==tgt}")
