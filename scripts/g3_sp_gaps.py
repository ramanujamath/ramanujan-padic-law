"""Numerical checks for the three steps that close (S_p) for (10,3,9) (inert subsection of anomalous_series_draft.tex).

 (1) prop:Wexact.  With w = lambda vec y_an(x) - Phi(x) vec y_an(x^p) (Dwork's Frobenius matrix Phi, lambda = chi_{-3}(p) p^2)
     and h = sum_m (g_m - chi p g_{m/p}) m^{-3} q^m, the exact identity of prop:Wexact gives
         w == chi p^2 vec(F h)   (mod p^3)      as power series in x, all three rows.
     Checked to x-degree M = p(p+1)/2 + 3p at p = 7, 11, 13 (and h is p-integral, an assert).
 (2) lem:tatefunc, the Ramanujan relation  A + B e(z) = 0,  e = thetaF/F(z) - 1/(2 pi y F(z) sqrt P(z)),
     tau_z = i y (q > 0) or 1/2 + i y (q < 0), q = x exp(F1/F), for all 13 series (A, B) of (10,3,9), to 35+ digits.
     F, thetaF and F1 are summed from their series for |z| < 1/36, and continued along the negative axis by the
     differential equation for z = -1/12.  Also prints pi (A + B theta)F(z), which is the algebraic constant C.
 (3) prop:LD, k_z = 1: for each z, the ordinary primes p <= 47 with T_s != 0 mod p, i.e. -eta_p p T_s != 0 mod p^2
     (the finite sum, read from data/anomalous/g3_sp_dwork.json); by Theorem thm:SpDwork, L^D(z) != 0 there.
     One such prime per z is all the proof needs.
Usage: python3 g3_sp_gaps.py   -> data/anomalous/g3_sp_gaps.json
"""
import sys, os, json
from fractions import Fraction as Fr
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import h1_frobenius as H, companion_eisenstein as CE, g3_sp_dwork as D
a, b, c = 10, 3, 9
SER = [('1/54', 1, 5), ('1/100', 3, 16), ('-1/12', 3, 8), ('1/324', 13, 80), ('-1/108', 13, 56), ('-1/2700', 253, 1976),
       ('-1/24300', 2239, 22568), ('1/39204', 899, 9520), ('-1/45', 2, 7), ('1/900', 1, 7), ('1/10404', 7, 65),
       ('-1/396', 7, 40), ('-1/1123596', 2587, 36040)]


def exact_identity(p):
    chi = 1 if p % 3 == 1 else -1; lam = chi * p * p
    M = p * (p + 1) // 2 + 3 * p
    Phi, G, F = H.frob(a, b, c, p, M)
    w = D.wser(Phi, p, M, lam)
    N = M; CE.N = N
    r = H.r_coeffs(a, b, c, N, 2); F0 = [r[n][0] for n in range(N)]; F1 = [r[n][1] for n in range(N)]
    qx = [Fr(0)] + CE.exp0(CE.mul(F1, CE.inv(F0)))[:N - 1]
    xq = CE.revert(qx); Fq = CE.compose(F0, xq)
    xo = xq[1:] + [Fr(0)]; tx = [(k + 1) * xq[k + 1] for k in range(N - 1)] + [Fr(0)]
    g = [2 * v for v in CE.mul(xq, CE.mul(Fq, CE.mul(tx, CE.inv(xo))))]       # g = 2 F^2 theta_q x  in q
    hq = [Fr(0)] + [(g[m] - (chi * p * g[m // p] if m % p == 0 else 0)) / Fr(m ** 3) for m in range(1, N)]
    integral = all(H.vp(x, p) >= 0 for x in hq if x)
    Fh = CE.mul(F0, CE.compose(hq, qx)); v = [Fh, D.th(Fh), D.th(D.th(Fh))]
    ok = all(H.vp(w[i][n] - chi * p * p * v[i][n], p) >= 3 for i in range(3) for n in range(N) if w[i][n] != chi * p * p * v[i][n])
    return {'p': p, 'chi': chi, 'degree': M, 'h_integral': integral, 'w_eq_chi_p2_vecFh_mod_p3': ok}


def ramanujan(dps=45, N=1400):
    mp.mp.dps = dps
    r = H.r_coeffs(a, b, c, N, 2)
    F0 = [mp.mpf(r[n][0].numerator) / r[n][0].denominator for n in range(N)]
    F1 = [mp.mpf(r[n][1].numerator) / r[n][1].denominator for n in range(N)]

    def at(x):   # F, thF, th2F, Y2 = F log|x| + F1 and its theta-derivatives, by series
        Fs = [mp.fsum(n ** k * F0[n] * x ** n for n in range(N)) for k in range(3)]
        Gs = [mp.fsum(n ** k * F1[n] * x ** n for n in range(N)) for k in range(3)]
        L = mp.log(abs(x))
        Y2 = [Fs[0] * L + Gs[0], Fs[1] * L + Fs[0] + Gs[1], Fs[2] * L + 2 * Fs[1] + Gs[2]]
        return Fs, Y2

    def cont_negative(x0, x1):   # x = -e^s, theta = d/ds; P th^3 Y = (60x-432x^2) th^2 Y + (32x-396x^2) th Y + (6x-108x^2) Y
        Fs, Y2 = at(x0)
        def rhs(s, Y):
            x = -mp.exp(s); P = 1 - 40 * x + 144 * x * x
            out = []
            for j in (0, 3):
                y0, y1, y2 = Y[j:j + 3]
                out += [y1, y2, ((60 * x - 432 * x * x) * y2 + (32 * x - 396 * x * x) * y1 + (6 * x - 108 * x * x) * y0) / P]
            return out
        f = mp.odefun(rhs, mp.log(-x0), Fs + Y2)
        Y = f(mp.log(-x1)); return Y[0:3], Y[3:6]

    rows = []
    for zs, A, B in SER:
        z = mp.mpf(Fr(zs).numerator) / Fr(zs).denominator
        Fs, Y2 = at(z) if abs(z) < mp.mpf(1) / 40 else cont_negative(mp.mpf(-1) / 60, z)
        F, tF = Fs[0], Fs[1]
        logabsq = Y2[0] / F                          # log|q| = log|x| + F1/F
        y = -logabsq / (2 * mp.pi)
        P = 1 - 4 * a * z + 16 * c * z * z
        e = tF / F - 1 / (2 * mp.pi * y * F * mp.sqrt(P))
        rows.append({'z': zs, 'A': A, 'B': B, 'q_sign': 1 if z > 0 else -1, 'F_z': mp.nstr(F, 15), 'y_z': mp.nstr(y, 15), 'abs_A_plus_Be': mp.nstr(abs(A + B * e), 3),
                     'digits_ok': bool(abs(A + B * e) < mp.mpf(10) ** (-35)), 'pi_AplusBtheta_F': mp.nstr(mp.pi * (A * F + B * tF), 25),
                     'method': 'series' if abs(z) < mp.mpf(1) / 40 else 'ODE continuation from -1/60'})
    return rows


def ordinary_nonvanishing():
    d = json.load(open(os.path.join(HERE, '..', 'data', 'anomalous', 'g3_sp_dwork.json')))
    out = {}
    for P in d['primes']:
        p = P['p']
        for s in P['series']:
            out.setdefault(s['z'], [])
            if s['type'] == 'ordinary' and s['minus_eta_p_Ts'] % (p * p):
                out[s['z']].append(p)
    return out


if __name__ == '__main__':
    ex = [exact_identity(p) for p in (7, 11, 13)]
    for r in ex: print(r)
    ram = ramanujan()
    for r in ram: print(r['z'], r['abs_A_plus_Be'], r['method'], r['pi_AplusBtheta_F'])
    nv = ordinary_nonvanishing()
    for z, ps in nv.items(): print(z, 'ordinary p with T_s != 0 mod p:', ps)
    summ = {'exact_identity_ok': all(r['w_eq_chi_p2_vecFh_mod_p3'] and r['h_integral'] for r in ex),
            'ramanujan_relation_ok': all(r['digits_ok'] for r in ram), 'points': len(ram),
            'every_z_has_ordinary_nonvanishing_prime': all(nv[z] for z in nv)}
    print(summ)
    json.dump({'exact_identity': ex, 'ramanujan_relation': ram, 'ordinary_nonvanishing': nv, 'summary': summ},
              open(os.path.join(HERE, '..', 'data', 'anomalous', 'g3_sp_gaps.json'), 'w'), indent=1)
