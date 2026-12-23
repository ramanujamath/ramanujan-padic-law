"""P3 constants thread: the Eisenstein side of (E_z) for the Atkin-Lehner-signed input.

For W in {1, W_2, W_3, W_6} (Q_W = 1, 2, 3, 6) let phi_W be the characteristic function of the K-stable lattice
I_W = W R (R = Eichler order of level 6 = L, I_Q = [[Q a, b],[6 c, Q d]] locally at Q | Q_W).  The divisor
Z(n Q_W, phi_W) is the graph of T_n W (n prime to 6).  For the CM pair (tau_z, u_+) of p3_gz_eisenstein.py this
computes the raw coefficient sums
    S_raw(m, phi)[l] = sum_{lambda >> 0, Tr lambda = m, Diff = {p_l}} b * tildeW_lambda(phi)   (lambda = m/2 + b sqrt d_F)
with the HONEST local factors (value W(1) off Diff, -W'(1) at Diff, also at the place above 2: no weight 1/2),
and the signed combination
    T(n) = sum_W (eps_W / Q_W) S_raw(n Q_W, phi_W),   eps = (+1, -1, +1, -1),
which is the coefficient sum of a weakly holomorphic input (the 6.4.a.a obstruction cancels: sum eps_W w_W = 0).
Prints T(n) prime by prime next to S_z(n) with the weight 1/2 of prop:P3archEis.
Usage: python3 eps_input.py z n1 n2 ...
"""
import sys, os, runpy, json
from fractions import Fraction as Fr
import numpy as np
from sympy import factorint
HERE = os.path.dirname(os.path.abspath(__file__))
E = runpy.run_path(os.path.join(HERE, '..', 'p3_gz_eisenstein.py'))
Local = E['Local']; wc = E['whittaker_coeffs']; hil = E['hil']; ordv_split = E['ordv_split']; ordp = E['ordp']
SER = E['SER']

class MLocal(Local):
    """Local with the lattice I_Q at p = Q (a = d = 0 mod p)."""
    def __init__(s, p, e, N, S1, S2, CC, DF, sub=False):
        Local.__init__(s, p, e, N, S1, S2, CC, DF)
        R = np.arange(p**e, dtype=np.int64)
        x, y, u, v = [t.ravel() for t in np.meshgrid(R, R, R, R, indexing='ij')]
        s.mask = (x % p == 0) & (v % p == 0) if sub else np.ones(len(x), dtype=bool)

def coeffs(loc, t0, t1, K):
    o = loc.ords(t0, t1)
    o = np.where(loc.mask, o, -10**9)
    q = loc.p if loc.ram else loc.p**2
    I = []
    for k in range(K + 1):
        cnt = int(np.sum(o >= k - loc.dord))
        I.append(Fr(q)**k * loc.volL * Fr(cnt, loc.n))
    return [I[0]] + [I[k] - I[k-1] for k in range(1, K + 1)]

class Book2:
    def __init__(s, z, e2=5, e3=3):
        A, B, C = SER[z]['form']; s.DF = DF = SER[z]['DF']; s.z = z
        S1 = [[B, 2*C], [-2*A, -B]]; S2 = [[-3, 2], [-6, 3]]
        import cmath
        tau = (-B + cmath.sqrt(B*B - 4*A*C))/(2*A)
        l1 = -(2*A*tau + B); l2 = 1j*3**0.5
        CC = int(round((l1*l2/DF**0.5).real))
        s.loc = {(2, False): MLocal(2, e2, 6, S1, S2, CC, DF), (2, True): MLocal(2, e2, 6, S1, S2, CC, DF, True),
                 (3, False): MLocal(3, e3, 6, S1, S2, CC, DF), (3, True): MLocal(3, e3, 6, S1, S2, CC, DF, True)}
        JI = np.array(S1) @ np.array(S2); s.a0 = Fr(1, 2); s.a1 = Fr(int(JI[0, 0] + JI[1, 1]), CC)/(4*DF)
        s.Na = s.a0**2 - DF*s.a1**2
    def S(s, m, sub2, sub3, bden=48, half2=False):
        DF = s.DF; t0 = Fr(m, 2); tot = {}
        K = int(m/(2*DF**0.5)*bden) + 1
        L2 = s.loc[(2, sub2)]; L3 = s.loc[(3, sub3)]
        for k in range(-K, K + 1):
            b = Fr(k, bden)
            if DF*b*b >= t0*t0: continue
            c2 = coeffs(L2, t0, b, 10)
            if not any(c2): continue
            c3 = coeffs(L3, t0, b, 6)
            if not any(c3): continue
            W2 = sum(c2); W3 = sum(c3)
            d2 = -sum(i*c for i, c in enumerate(c2)); d3 = -sum(i*c for i, c in enumerate(c3))
            Nl = t0*t0 - DF*b*b; x = Nl/s.Na
            diff = []
            if hil(x, -3, 2) == -1: diff.append((2, None))
            if hil(x, -3, 3) == -1: diff.append((3, None))
            rho = Fr(1)
            ls = (set(factorint(abs(Nl.numerator))) | set(factorint(abs(s.Na.numerator)))) - {2, 3}
            for l in sorted(ls):
                if pow(DF % l, (l-1)//2, l) == 1:
                    for sg in (1, -1):
                        kl = ordv_split(t0, b, l, sg, DF); ka = ordv_split(s.a0, s.a1, l, sg, DF)
                        if pow((-3) % l, (l-1)//2, l) == 1: rho *= kl + 1
                        else:
                            if (kl - ka) % 2: diff.append((l, kl))
                            elif kl % 2: rho *= 0
                else:
                    rho *= ordp(Nl.numerator, l)//2 + 1
            if len(diff) != 1 or rho == 0: continue
            p0, k0 = diff[0]
            f2 = d2 if p0 == 2 else W2; f3 = d3 if p0 == 3 else W3
            other = Fr(k0 + 1, 2) if p0 not in (2, 3) else 1
            tW = f2*f3*other*rho
            if half2 and p0 == 2: tW /= 2
            tot[p0] = tot.get(p0, 0) + b*tW
        return {l: v for l, v in tot.items() if v}

EPS = {1: 1, 2: -1, 3: 1, 6: -1}
def T(bk, n):
    out = {}
    for Q, e in EPS.items():
        for l, v in bk.S(n*Q, Q % 2 == 0, Q % 3 == 0).items():
            out[l] = out.get(l, 0) + Fr(e, Q)*v
    return {l: v for l, v in out.items() if v}

if __name__ == '__main__':
    z = sys.argv[1]; bk = Book2(z)
    for n in [int(a) for a in sys.argv[2:]]:
        t = T(bk, n); s = bk.S(n, False, False, half2=True); s1 = bk.S(n, False, False)
        ratio = {int(l): str(t.get(l, 0)/s[l]) if s.get(l) else ('0' if not t.get(l) else 'inf') for l in set(t) | set(s)}
        print(json.dumps({'z': z, 'n': n, 'T': {int(l): str(v) for l, v in t.items()},
                          'S_half': {int(l): str(v) for l, v in s.items()}, 'S_one': {int(l): str(v) for l, v in s1.items()},
                          'T/S_half': ratio}), flush=True)
