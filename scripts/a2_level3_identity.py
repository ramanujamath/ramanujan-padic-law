"""Numerical shape of the level-3 twisted averages (rem:level3num).
S(z) := sum_Q chi_Delta(Q) G_2^{(3)}(tau_Q, P_{-3}) (four Heegner points of disc D, chi_Delta as in a2_twisted_divisor.py,
values from a2_level3_reduction.py: S = 3 F(u_-), accuracy ~1e-5). Compare sqrt|d1 d2 Delta| * S, d2 = -3, with
log|W_z/W_z'| for the W_z of obs:G1zhigh(b). Result (2026-12-19): ratios 36.00, 36.00, -9.000, -9.000."""
import math
s177 = math.sqrt(177); Ws = -(25828210572268910247 + 3411353848357787681*s177); Wsp = -(25828210572268910247 - 3411353848357787681*s177)
rows = [('1/900', 21, -8, -0.164960, math.sqrt(6) - 16, -math.sqrt(6) - 16),
        ('1/10404', 13, -24, -0.126077, 71 - 8*math.sqrt(2), 71 + 8*math.sqrt(2)),
        ('-1/396', 12, -11, -0.212106, 561 + 161*math.sqrt(33), 561 - 161*math.sqrt(33)),
        ('-1/1123596', 12, -59, -0.084125, Ws, Wsp)]
for z, d1, Dl, Fm, W, Wp in rows:
    S = 3*Fm; lhs = math.sqrt(abs(d1*3*Dl))*S; L = math.log(abs(W/Wp))
    print(f'z={z}: sqrt|d1 d2 Delta| * S = {lhs:.5f}, log|W/W\'| = {L:.6f}, ratio = {lhs/L:.4f}')
