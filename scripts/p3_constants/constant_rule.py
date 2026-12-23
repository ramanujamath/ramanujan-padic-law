"""P3 constants thread: the overall constant gamma_z of (E_z) from the normalizations of [BLY, (2.53), (2.62)].

Rule: for a big CM pair whose real quadratic field F is ramified only at 2 and 3 and whose local factors at 2 and 3
are counted as in p3_gz_eisenstein.py (raw tW, no Haar-measure or L-factor normalization),
    G_2(T_n Z(W_alpha)) - G_2(T_n Z(W_alpha^vee))  =  (N_2 N_3 / Lambda(0,chi)) * sum_b b * tW_raw * log Nm(p)
at the primes l >= 5 (G_2 = sum_{Gamma_0(N)/+-1} Q_1, the normalization of thm:A1; J oriented so that alpha < 0),
    N_v = |D_E/D_F|_v^{-1/2} L(1,chi_v) vol(O_{F,v})          (BLY (2.53), self-dual measure on F_v),
    Lambda(0,chi) = L(0,chi_{E/F}) = L(0,chi_{-3}) L(0,chi_{D}).
Checked on three pairs: (tau_z,u_+) on X_0(6)^2 for z = -1/12, 1/100 (against gamma_z = c_z/sqrt(3|D_z|), c_z = 36, 72
of prop:P3archEis), and the cusp-form-free pair (rho, i/2) on X_0(4)^2 of rem:L8archcal (against its Green-function
difference (1/sqrt3) log(11/27) in the normalization G_4 = -2 sum_{/+-} Q_1 = -2 G_2, lem:L8archeichler).
Writes data/anomalous/p3_constants/constant_rule.json.
"""
import os, sys, json, math, runpy
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))

def absp(x, p):
    x = Fr(x); n, d, v = x.numerator, x.denominator, 0
    while n % p == 0: n //= p; v += 1
    while d % p == 0: d //= p; v -= 1
    return Fr(1, p**v) if v >= 0 else Fr(p**(-v))

def Nv(DE, DF, p, kind):
    # |D_E/D_F|_v^{-1/2} with v | p ramified in F (|x|_v = |x|_p^2), times L(1,chi_v), times vol(O_{F,v}) = |D_F|_p^{1/2}
    a = 1/float(absp(Fr(DE, DF), p))
    L1 = {'inert': 1/(1 + 1/p), 'split': 1/(1 - 1/p), 'ram': 1.0}[kind]
    return a*L1*math.sqrt(float(absp(DF, p)))

PAIRS = {
    '-1/12':  dict(DE=144, DF=12, d=3, kinds={2: 'inert', 3: 'inert'}, Lam=Fr(1, 3)*Fr(1, 2), cz=36, D=-4),
    '1/100':  dict(DE=576, DF=24, d=6, kinds={2: 'inert', 3: 'split'}, Lam=Fr(1, 3)*1, cz=72, D=-8),
    'calib':  dict(DE=144, DF=12, d=3, kinds={2: 'inert', 3: 'inert'}, Lam=Fr(1, 3)*Fr(1, 2)),
}
out = {}
for k, P in PAIRS.items():
    N = Nv(P['DE'], P['DF'], 2, P['kinds'][2])*Nv(P['DE'], P['DF'], 3, P['kinds'][3])
    pred = N/float(P['Lam'])
    row = {'N2N3': N, 'Lambda0': str(P['Lam']), 'gamma_predicted': pred, 'gamma_over_sqrt_dF': pred/math.sqrt(P['d'])}
    if 'cz' in P:
        row['gamma_from_prop_P3archEis'] = P['cz']/math.sqrt(3*abs(P['D']))
    out[k] = row
# the calibration pair: S_raw with J oriented so that alpha < 0 at sqrt3 > 0
C = runpy.run_path(os.path.join(HERE, 'calib.py'), run_name='lib')
bk = C['PairBook']((1, 1, 1), (4, 0, 1), 4, 3)
S = bk.S(1, False, False)
sgn = 1 if float(bk.a0) - 3**0.5*float(bk.a1) < 0 and float(bk.a0) + 3**0.5*float(bk.a1) > 0 else -1
# alpha = a0 + a1 sqrt3 must be negative at the embedding used for lambda - lambda'; flip b if it is positive there
alpha_plus = float(bk.a0) + 3**0.5*float(bk.a1)
orient = 1 if alpha_plus < 0 else -1
Sor = orient*sum(float(v)*math.log(l) for l, v in S.items())
truth_G2 = -0.5*math.log(11/27)/math.sqrt(3)       # G_2 = -G_4/2
out['calib'].update({'S_raw': {int(l): str(v) for l, v in S.items()}, 'alpha': [str(bk.a0), str(bk.a1)],
                     'orientation_sign': orient, 'truth_G2_difference': truth_G2,
                     'predicted_G2_difference': out['calib']['gamma_predicted']*Sor,
                     'ratio': truth_G2/(out['calib']['gamma_predicted']*Sor)})
os.makedirs(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_constants'), exist_ok=True)
json.dump(out, open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_constants', 'constant_rule.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
