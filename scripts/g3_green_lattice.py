"""Direct higher Green function G_2 on Gamma_0(N) by lattice summation, and comparison with the regularized value V
of g3_archimedean_green.py.
  G_2(t1,t2) = sum_{gamma in Gamma_0(N)} Q_1(1 + |t1 - gamma t2|^2 / (2 Im t1 Im gamma t2)),  Q_1(t) = (t/2) log((t+1)/(t-1)) - 1,
summed over cosets (c,d), |c| <= C, |d| <= 3C, and translations |n| <= 400; Richardson extrapolation in C (200,400,800);
signed sum G^eps(t1,t2) = G_2(t1,t2) + sum_Q eps_Q G_2(t1, W_Q t2) with eps_Q the Atkin-Lehner signs of g = 2 x h.
Results (2026-12-14, accuracy ~1e-6):
  (10,3,9): G^eps = -3 V   (1/100, 1/324, -1/108);   L8: G^eps = -2 sqrt2 V (1/64);   (17,6,72): see output;
  6A (1/96, 1/320, 1/896, -1/49) and L5 (1/72): G^eps = 0 identically (to 1e-6), while V != 0.
So for the real-k families the regularized value V is the signed higher Green function; for the imaginary-k families
(6A, L5) the signed Green function vanishes, matching log|W| - log|W'| = 0 at the real place for W in an imaginary field.
Needs numpy, mpmath/cypari2 (for V)."""
import numpy as np, math, cmath, os, runpy
HERE = os.path.dirname(os.path.abspath(__file__))
def Q1(t):
    out = np.empty_like(t); big = t > 8; tb = t[big]; u = 1/tb**2
    out[big] = u*(1/3 + u*(1/5 + u*(1/7 + u*(1/9 + u*(1/11 + u/13)))))
    ts = t[~big]; out[~big] = 0.5*ts*np.log((ts + 1)/(ts - 1)) - 1.0; return out
def coset_reps(N, C):
    reps = [(1, 0, 0, 1)]
    for c in range(N, C + 1, N):
        for d in range(-3*C, 3*C + 1):
            if math.gcd(c, d) != 1: continue
            a = pow(d, -1, c) if c > 1 else 1; b = (a*d - 1)//c; reps.append((a, b, c, d))
    return reps
_R = {}
def green(t1, t2, N, C, M=400):
    if (N, C) not in _R: _R[(N, C)] = np.array(coset_reps(N, C), float)
    R = _R[(N, C)]; gt = (R[:, 0]*t2 + R[:, 1])/(R[:, 2]*t2 + R[:, 3]); gt = gt.real % 1.0 + 1j*gt.imag
    n = np.arange(-M, M + 1); tot = 0.0
    for ch in np.array_split(gt, max(1, len(gt)//2000)):
        z = ch[:, None] + n[None, :]; t = 1 + np.abs(t1 - z)**2/(2*t1.imag*z.imag); tot += np.sum(Q1(t))
    return tot
def wmat(N, Q):
    R = N//Q
    for a in range(1, 60):
        if math.gcd(Q*a, R) != 1: continue
        d = pow(Q*a, -1, R) if R > 1 else 1; b = (Q*a*d - 1)//R
        if Q*a*d - R*b == 1: return Q*a, b, N, Q*d
def G_signed(t1, tp, N, signs):
    vals = []
    for C in (200, 400, 800):
        tot = green(t1, tp, N, C)
        for Q, e in signs.items():
            A, B, C_, D = wmat(N, Q); tot += e*green(t1, (A*tp + B)/(C_*tp + D), N, C)
        vals.append(tot)
    return vals[-1] + (vals[-1] - vals[-2])/3
if __name__ == '__main__':
    Gm = runpy.run_path(os.path.join(HERE, 'g3_archimedean_green.py')); pari = Gm['pari']
    def V(fam, z):
        (a, b, c), N, eps, Dp = Gm['FAMS'][fam]
        pari(f'[G,XT]=gser({a},{b},{c},600); Gv=Vecrev(G); p0={Gm["APERY"][fam]};')
        pari(f'zz={z}; qz=(()->my(q=1.*zz); for(it=1,300, q=q-(subst(XT,X,q)-zz)/subst(deriv(XT),X,q)); q)(); tz=log(qz+0.*I)/(2*Pi*I); if(imag(tz)<0,tz=conj(tz)); yz=imag(tz);')
        return float(pari('real(E2(tz)+(E3(tz)-p0)/(2*Pi*yz))')), complex(pari('tz'))
    s3 = math.sqrt(3); s2 = math.sqrt(2)
    tests = [('(10,3,9)', '1/100', 6, {2: -1, 3: 1, 6: -1}, 0.5 + 1j/(2*s3)), ('L8 (12,4,32)', '1/64', 8, {8: -1}, 0.5 + 1j/(2*s2)),
             ('(17,6,72)', '1/81', 12, {3: -1, 4: 1, 12: -1}, 0.5 + 1j/math.sqrt(6)),
             ('6A (7,2,-8)', '1/96', 6, {2: 1, 3: -1, 6: -1}, 1/3 + 1j/(3*s2)), ('L5 (11,3,-1)', '1/72', 5, {5: -1}, (2 + 1j)/5)]
    for fam, z, N, sg, tp in tests:
        v, tz = V(fam, z); g = G_signed(tz, tp, N, sg)
        print(fam, z, 'V =', v, ' G_signed =', g, ' G/V =', g/v, flush=True)

def l9_test():
    """L9 (level 36, AL signs all +, poles i/6 and 1/2 + i/3, both CM of fundamental discriminant -4).
    Fit X_inf-type target sqrt(P)/(2cBz) * log W = alpha G^eps(.,p_a) + beta G^eps(.,p_b) on 1/640332 and -1/54, predict -1/243.
    Result (2026-12-14): alpha = 0.2234, beta = -0.3738, predicted -0.07994 vs -0.07991 (rel. 4e-4, lattice error ~1e-5)."""
    from fractions import Fraction as Fr
    def Gx(t1, t2, N):
        v = [green(t1, t2, N, C) for C in (360, 720, 1440)]; return v[-1] + (v[-1] - v[-2])/3
    def Gs(t1, tp):
        tot = Gx(t1, tp, 36)
        for Q in (4, 9, 36):
            A, B, C_, D = wmat(36, Q); tot += Gx(t1, (A*tp + B)/(C_*tp + D), 36)
        return tot
    pa, pb = 1j/6, 0.5 + 1j/3
    pts = {50: (1j*math.sqrt(163)/6, '1/640332', 786638, {2: -2, 7: -20, 11: 16}), 51: (0.5 + 2j/3, '-1/54', 7, {2: 1}),
           52: (0.5 + 1j*math.sqrt(4032)/72, '-1/243', 133, {3: 2})}
    rows = []
    for i, (t, z, B, W) in pts.items():
        zf = Fr(z); P = 1 - 36*zf + 432*zf*zf
        target = math.sqrt(float(P))/(2*27*B*float(zf))*sum(float(e)*math.log(p) for p, e in W.items())
        rows.append((Gs(t, pa), Gs(t, pb), target))
    M = np.array([[r[0], r[1]] for r in rows[:2]]); y = np.array([r[2] for r in rows[:2]])
    al, be = np.linalg.solve(M, y)
    return al, be, al*rows[2][0] + be*rows[2][1], rows[2][2]
