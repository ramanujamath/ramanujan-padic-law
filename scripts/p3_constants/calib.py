"""P3 constants thread: the overall constant of the Eisenstein side, in one fixed reading of [BLY, Cor. 5.2 proof].

Literal formula (BLY normalization G_BLY = -2 sum_{Gamma_0(N)/+-1} Q_1, Phi^1 of the input q^{-n} e_0):
   Phi^1(Z(W_alpha)) - Phi^1(Z(W_alpha^vee)) = (deg Z(W)/Lambda(0,chi)) sum_{Tr lambda = n} (lambda - lambda') a_lambda,
   a_lambda = -tildeW_lambda log Nm(p),  tildeW = 4 * N_2 N_3 * tW_raw,
   N_v = |D_E/D_F|_v^{-1/2} L(1,chi_v) vol(O_{F,v})   (the normalizations of rem:L8archcal),
with deg Z(W) = 2 m, Phi^1(pt) = -n G_BLY(T_n z1, z2) (BLY Cor. 2.4).  Hence
   n (G_BLY(T_n tau, u) - G_BLY(T_n tau', u)) = K_lit * S_raw(n),  K_lit = 16 sqrt(d_F) N_2 N_3 / Lambda(0,chi),
where S_raw(n) = sum_b b tW_raw log Nm(p) is the sum of p3_gz_eisenstein.py with natural weights.
This script evaluates S_raw for an arbitrary CM pair and level and prints K_lit S_raw.
"""
import sys, os, runpy, json, cmath, math
from fractions import Fraction as Fr
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
M = runpy.run_path(os.path.join(HERE, 'eps_input.py'), run_name='x')
MLocal = M['MLocal']; Book2 = M['Book2']

class PairBook(Book2):
    def __init__(s, form1, form2, N, DF, e2=5, e3=3):
        A, B, C = form1; A2, B2, C2 = form2; s.DF = DF
        S1 = [[B, 2*C], [-2*A, -B]]; S2 = [[B2, 2*C2], [-2*A2, -B2]]
        tau = (-B + cmath.sqrt(B*B - 4*A*C))/(2*A); u = (-B2 + cmath.sqrt(B2*B2 - 4*A2*C2))/(2*A2)
        l1 = -(2*A*tau + B); l2 = -(2*A2*u + B2)
        CC = int(round((l1*l2/DF**0.5).real)); assert abs(l1*l2/DF**0.5 - CC) < 1e-9, l1*l2/DF**0.5
        s.CC = CC
        s.loc = {(2, False): MLocal(2, e2, N, S1, S2, CC, DF), (3, False): MLocal(3, e3, N, S1, S2, CC, DF)}
        JI = np.array(S1) @ np.array(S2); s.a0 = Fr(1, 2); s.a1 = Fr(int(JI[0, 0] + JI[1, 1]), CC)/(4*DF)
        s.Na = s.a0**2 - DF*s.a1**2

def logsum(S):
    return sum(float(v)*math.log(l) for l, v in S.items())

if __name__ == '__main__':
    out = {}
    # calibration pair of rem:L8archcal: (rho, i/2) on X_0(4)^2, F = Q(sqrt3), E = F(i); truth from lem:L8archeichler:
    # G_4(rho, i/2) - G_4(rho'', i/2) = (1/sqrt3) log(11/27), G_4 = -2 sum_{/+-} Q_1 = G_BLY.
    bk = PairBook((1, 1, 1), (4, 0, 1), 4, 3)
    S = bk.S(1, False, False)
    truth = math.log(11/27)/math.sqrt(3)
    out['calib'] = {'S_raw': {int(l): str(v) for l, v in S.items()}, 'S_raw_num': logsum(S), 'truth_GBLY_diff': truth,
                    'truth/S_raw': truth/logsum(S), 'alpha': [str(bk.a0), str(bk.a1)], 'CC': bk.CC}
    print(json.dumps(out['calib']), flush=True)
