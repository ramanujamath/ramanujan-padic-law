"""The unit exponent of the Legendre-type series at the real place (thread 2026-12-19, prop:legarch).

For Leg32 (X_0(4), pole t = 1/2, tau_u = i/2) and Leg54 (X_0(3), pole tau_u = i/sqrt3) put, in the Legendre / cubic
parameter t of lem:leggeom (f0 = 2F1(a,1-a;1;t), F = (1-2t) f0^2, x = -t(1-t)/(K(1-2t)^2), g = 2 F theta_q x):
    E1 = theta_q^{-1} g = -(2/K) int_0^t f0^2/(1-2s)^2 ds,   E_{j+1} = int_0^t E_j ds/(s(1-s) f0(s)^2),
    V(tau) = E2 + (E3 - p0)/(2 pi y),  y = Im tau,   X_inf(z) = 2 c B z V(tau_z)/(1 - lam z).
These are the formulas of prop:archprime with dlog q = dt/(t(1-t) f0^2) (theta_q t = t(1-t) f0^2).
All coefficients are computed as power series in t to NT terms at DPS digits; |t_z| <= 0.147 for all twelve series.
Tail bound (majorant series, all coefficients of f0 lie in (0,1]): f0^2 << (1-s)^-2, 1/f0 << 1/(1-(f0-1)) << (1-s)/(1-2s),
so E1 << (1-2s)^-3/(3K), E1/s << (2/K)(1-2s)^-3, 1/((1-s)f0^2) << (1-2s)^-3, E2 << (1-2s)^-5/(5K),
E2/s << (2/K)(1-2s)^-5, E3 << (1-2s)^-7/(7K). So both tails after NT terms are at most
C(NT+6,6) (2|t|)^NT/(1-2|t|)^7, and the error of X_inf is at most |k| (1 + 1/(2 pi y)) times that (printed as tail).
The script also checks the majorants on the computed coefficients.

Outputs, for each series: X_inf with p0 = (1/2) L(chi_D, 2) (D = -3 Leg54, -4 Leg32), the target r b_inf(W_z) of the table
of cor:legremain (b_inf(beta) = log|beta/beta'|/(2 sqrt m), log W for rational W), and their difference; then the
(Arch') fit: c and p0 solved from two rational series (Leg54: 1/300, -1/1350; Leg32: 1/576, -1/192 with y = 1 from
thm:leg192), checked on the others, and the resulting unit exponent y with its distance from the table value.
Usage: python3 scripts/leg_unit_arch.py [DPS] [NT]  -> data/anomalous/outside/leg_unit_arch.txt
       python3 scripts/leg_unit_arch.py --certify  -> leg_unit_arch_certified.txt (mpmath.iv interval arithmetic,
       360 digits, 900 terms; proves the enclosures of prop:legarch)"""
import sys, os, math
import mpmath as mp
from fractions import Fraction as Fr
DPS = int(sys.argv[1]) if len(sys.argv) > 1 and __name__ == '__main__' and sys.argv[1][0] != '-' else 330
NT = int(sys.argv[2]) if len(sys.argv) > 2 and __name__ == '__main__' and sys.argv[1][0] != '-' else 900
mp.mp.dps = DPS + 20
def mul(a, b, N):
    c = [mp.mpf(0)]*N
    for i in range(N):
        ai = a[i]
        if ai == 0: continue
        for j in range(N - i): c[i + j] += ai*b[j]
    return c
def inv(a, N):
    b = [mp.mpf(0)]*N; b[0] = 1/a[0]
    for n in range(1, N): b[n] = -mp.fsum(a[k]*b[n - k] for k in range(1, n + 1))/a[0]
    return b
FAM = {'Leg32': dict(a=Fr(1, 2), K=16, c=256, lam=64, D=-4), 'Leg54': dict(a=Fr(1, 3), K=27, c=729, lam=108, D=-3)}
def series(fam, N):
    a = mp.mpf(FAM[fam]['a'].numerator)/FAM[fam]['a'].denominator; K = FAM[fam]['K']
    f0 = [mp.mpf(1)]
    for n in range(1, N): f0.append(f0[-1]*(n - 1 + a)*(n - a)/n**2)
    f02 = mul(f0, f0, N)
    h = mul(f02, [mp.mpf(n + 1)*mp.mpf(2)**n for n in range(N)], N)
    E1 = [mp.mpf(0)] + [-2*h[n]/K/(n + 1) for n in range(N - 1)]
    w = mul(inv(f02, N), [mp.mpf(1)]*N, N)
    def integ(E):
        u = mul([E[n + 1] for n in range(N - 1)] + [mp.mpf(0)], w, N)
        return [mp.mpf(0)] + [u[n]/(n + 1) for n in range(N - 1)]
    E2 = integ(E1); E3 = integ(E2)
    return E2, E3
def ev(c, t):
    s = mp.mpf(0)
    for x in reversed(c): s = s*t + x
    return s
def m(x): return mp.mpf(x.numerator)/x.denominator
# (index, family, z, B, quadratic form (a,b,c) of tau_z, W data)
SER = [(53, 'Leg32', Fr(-1, 192), 4, (4, 0, 3), ('q', 3, [((2, 1), 1)])),
       (54, 'Leg32', Fr(1, 576), 8, (4, -4, 5), ('r', {3: Fr(-1, 2)})),
       (55, 'Leg32', Fr(-1, 4032), 8, (4, 0, 7), ('q', 7, [((2, 1), Fr(1, 2)), ((8, 3), Fr(-1, 8))])),
       (56, 'Leg54', Fr(-1, 108), 3, (3, 0, 2), ('q', 2, [((1, 1), 3)])),
       (57, 'Leg54', Fr(1, 300), 32, (1, -1, 1), ('r', {2: 6, 5: -12})),
       (58, 'Leg54', Fr(-1, 1350), 81, (3, 0, 4), ('r', {2: 3, 5: Fr(3, 2)})),
       (59, 'Leg54', Fr(1, 1836), 96, (3, -3, 5), ('q', 17, [((Fr(3, 2), Fr(1, 2)), 36), ((4, 1), -24)])),
       (60, 'Leg54', Fr(-1, 3267), 15, (3, 0, 5), ('q', 5, [((4, 1), Fr(-36, 25)), ((Fr(1, 2), Fr(1, 2)), Fr(84, 25))])),
       (61, 'Leg54', Fr(1, 8748), 160, (3, -3, 7), ('r', {2: Fr(-2, 5), 3: Fr(-4, 5)})),
       (62, 'Leg54', Fr(1, 110700), 6144, (3, -3, 11), ('q', 41, [((Fr(7, 2), Fr(1, 2)), 36), ((6, 1), -72), ((32, 5), 12)])),
       (63, 'Leg54', Fr(1, 326700), 18144, (3, -3, 13), ('r', {2: Fr(30, 7), 5: Fr(12, 7), 11: Fr(-24, 7)})),
       (64, 'Leg54', Fr(1, 27000108), 1500000, (3, -3, 23), ('q', 89, [((Fr(9, 2), Fr(1, 2)), 108), ((6, 1), -72), ((500, 53), -24)]))]
def tz(fam, z):
    K = FAM[fam]['K']; A = 4*K*z - 1; B = 1 - 4*K*z; C = K*z
    return (-m(B) + mp.sqrt(m(B*B - 4*A*C)))/(2*m(A))
def tau_check(fam, t, form):
    a = mp.mpf(FAM[fam]['a'].numerator)/FAM[fam]['a'].denominator
    F = lambda s: mp.hyp2f1(a, 1 - a, 1, s)
    tau = 1j*F(1 - t)/F(t)/(2 if fam == 'Leg32' else mp.sqrt(3))
    A, B, C = form; ex = (-B + 1j*mp.sqrt(4*A*C - B*B))/(2*A)
    return abs(tau - ex)
def bW(Wd):
    if Wd[0] == 'r': return mp.fsum(m(Fr(e))*mp.log(p) for p, e in Wd[1].items()), None
    _, mm, lst = Wd; s = mp.sqrt(mm)
    def b(u, v): u = m(Fr(u)); v = m(Fr(v)); return (mp.log(abs(u + v*s)) - mp.log(abs(u - v*s)))/(2*s)
    return mp.fsum(m(Fr(e))*b(u, v) for (u, v), e in lst), lst

def certify(NT=900, DPS=360):
    """Interval-arithmetic version (mpmath.iv, outward rounding) of the fit and of y; adds the truncation bound."""
    from mpmath import iv
    iv.dps = DPS
    def ser(fam, N):
        a = iv.mpf(FAM[fam]['a'].numerator)/FAM[fam]['a'].denominator; K = FAM[fam]['K']
        f0 = [iv.mpf(1)]
        for n in range(1, N): f0.append(f0[-1]*(n - 1 + a)*(n - a)/n**2)
        def mu(x, y):
            c = [iv.mpf(0)]*N
            for i in range(N):
                for j in range(N - i): c[i + j] += x[i]*y[j]
            return c
        f02 = mu(f0, f0)
        h = mu(f02, [iv.mpf(n + 1)*iv.mpf(2)**n for n in range(N)])
        E1 = [iv.mpf(0)] + [-2*h[n]/K/(n + 1) for n in range(N - 1)]
        b = [iv.mpf(0)]*N; b[0] = 1/f02[0]
        for n in range(1, N):
            acc = iv.mpf(0)
            for k in range(1, n + 1): acc += f02[k]*b[n - k]
            b[n] = -acc/f02[0]
        w = mu(b, [iv.mpf(1)]*N)
        def integ(E):
            u = mu([E[n + 1] for n in range(N - 1)] + [iv.mpf(0)], w)
            return [iv.mpf(0)] + [u[n]/(n + 1) for n in range(N - 1)]
        E2 = integ(E1); E3 = integ(E2)
        # majorant check (with a factor 2 of slack, since E2_1 attains the bound), rigorous on the intervals
        for n in range(N):
            assert abs(E2[n]).b <= (iv.mpf(math.comb(n + 4, 4))*iv.mpf(2)**n*2/(5*K)).a, (fam, n)
            assert abs(E3[n]).b <= (iv.mpf(math.comb(n + 6, 6))*iv.mpf(2)**n*2/(7*K)).a, (fam, n)
        return E2, E3
    def evi(c, t, tail):
        s = iv.mpf(0)
        for x in reversed(c): s = s*t + x
        return s + iv.mpf([-tail, tail])
    lines = []
    def Q(x): lines.append(x); print(x, flush=True)
    Q(f'certify: interval arithmetic at {DPS} digits, {NT} terms')
    SS = {fam: ser(fam, NT) for fam in FAM}
    R = {}
    for i, fam, z, B, form, Wd in SER:
        K = FAM[fam]['K']; lam = FAM[fam]['lam']; A_, B_, C_ = form
        zi = iv.mpf(z.numerator)/z.denominator
        # t_z: the root of (4Kz-1)t^2 + (1-4Kz)t + Kz = 0 taken in tz()
        Aq = 4*K*zi - 1; Bq = 1 - 4*K*zi; Cq = K*zi
        t = (-Bq + iv.sqrt(Bq*Bq - 4*Aq*Cq))/(2*Aq)
        y = iv.sqrt(iv.mpf(4*A_*C_ - B_*B_))/(2*A_)
        r = 2*abs(t).b
        tail = iv.mpf(math.comb(NT + 6, 6))*iv.mpf(r)**NT/(1 - iv.mpf(r))**7
        tail = tail.b
        E2, E3 = SS[fam]
        U = evi(E2, t, tail) + evi(E3, t, tail)/(2*iv.pi*y)
        k = 2*FAM[fam]['c']*B*zi/(1 - lam*zi)
        if Wd[0] == 'r':
            T = iv.mpf(0)
            for p, e in Wd[1].items(): T += iv.mpf(Fr(e).numerator)/Fr(e).denominator*iv.log(p)
            R[i] = (k, U, y, T, None)
        else:
            _, mm, lst = Wd; sq = iv.sqrt(mm)
            def bi(u, v):
                u = iv.mpf(Fr(u).numerator)/Fr(u).denominator; v = iv.mpf(Fr(v).numerator)/Fr(v).denominator
                return (iv.log(abs(u + v*sq)) - iv.log(abs(u - v*sq)))/(2*sq)
            rest = iv.mpf(0)
            for (u, v), e in lst[:-1]: rest += iv.mpf(Fr(e).numerator)/Fr(e).denominator*bi(u, v)
            (u, v), ytab = lst[-1]; bu = bi(u, v)
            R[i] = (k, U, y, rest, (bu, Fr(ytab)))
    for fam, (i1, i2, quad) in {'Leg54': (57, 58, [56, 59, 60, 62, 64]), 'Leg32': (54, 53, [55])}.items():
        # T_j = c k_j U_j - d k_j/(2 pi y_j), unknowns c, d = c p0 (for 53 the known target is 1 * b_inf(unit))
        def row(i):
            k, U, y, T, ex = R[i]
            if ex is not None: T = T + iv.mpf(ex[1].numerator)/ex[1].denominator*ex[0]
            return k*U, -k/(2*iv.pi*y), T
        a11, a12, b1 = row(i1); a21, a22, b2 = row(i2)
        det = a11*a22 - a12*a21
        c = (b1*a22 - a12*b2)/det; d = (a11*b2 - a21*b1)/det
        Q(f' {fam}: c in 1 + [{mp.nstr(mp.mpf((c - 1).a), 3)}, {mp.nstr(mp.mpf((c - 1).b), 3)}], p0 = d/c, width {mp.nstr(mp.mpf((d/c).delta), 3)}')
        for i in quad:
            k, U, y, rest, (bu, ytab) = R[i]
            yv = (c*(k*U) - d*k/(2*iv.pi*y) - rest)/bu
            dev = yv - iv.mpf(ytab.numerator)/ytab.denominator
            Q(f'   series {i}: y - y_table in [{mp.nstr(mp.mpf(dev.a), 3)}, {mp.nstr(mp.mpf(dev.b), 3)}]')
    return lines

out = []
def main():
    def P(*a):
        s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
    P(f'DPS={DPS} NT={NT}')
    S = {fam: series(fam, NT) for fam in FAM}
    for fam in FAM:
        K = FAM[fam]['K']; E2, E3 = S[fam]
        okm = all(abs(E2[n]) <= mp.binomial(n + 4, 4)*mp.mpf(2)**n/(5*K) and abs(E3[n]) <= mp.binomial(n + 6, 6)*mp.mpf(2)**n/(7*K) for n in range(NT))
        P(f'{fam}: majorants hold on all {NT} computed coefficients: {okm}')
    p0 = {'Leg54': (mp.zeta(2, mp.mpf(1)/3) - mp.zeta(2, mp.mpf(2)/3))/18, 'Leg32': mp.catalan/2}
    rows = {}
    for i, fam, z, B, form, Wd in SER:
        E2, E3 = S[fam]; t = tz(fam, z); A_, B_, C_ = form
        y = mp.sqrt(4*A_*C_ - B_*B_)/(2*A_)
        k = 2*FAM[fam]['c']*B*m(z)/(1 - FAM[fam]['lam']*m(z))
        tail = abs(k)*(1 + 1/(2*mp.pi*y))*mp.binomial(NT + 6, 6)*(2*abs(t))**NT/(1 - 2*abs(t))**7
        U = ev(E2, t) + ev(E3, t)/(2*mp.pi*y)
        X = k*(U - p0[fam]/(2*mp.pi*y)); T, lst = bW(Wd)
        rows[i] = (fam, z, k, U, y, T, Wd)
        P(f'{i} {fam} z={z} t={mp.nstr(t, 12)} |tau(t)-tau_form|={mp.nstr(tau_check(fam, t, form), 3)} tail<={mp.nstr(tail, 3)}')
        P(f'    X_inf={mp.nstr(X, 40)}  target={mp.nstr(T, 40)}  X_inf-target={mp.nstr(X - T, 5)}')
    # (Arch') fit: under (Mot_z), b_inf(beta_mot) = c X_inf(z); X_inf = k (U - p0/(2 pi y)) is affine in the unknown p0.
    P('(Arch\') fit of (c, p0) from two series with known beta_mot:')
    fits = {'Leg54': (57, 58, [61, 63], [56, 59, 60, 62, 64]), 'Leg32': (54, 53, [], [55])}
    for fam, (i1, i2, chk, quad) in fits.items():
        # T = c k (U - p0/(2 pi y)) = (c k U) - (c p0) k/(2 pi y): unknowns c, d = c p0
        M = mp.matrix([[rows[i][2]*rows[i][3], -rows[i][2]/(2*mp.pi*rows[i][4])] for i in (i1, i2)])
        rhs = mp.matrix([rows[i1][5], rows[i2][5]]); c, d = mp.lu_solve(M, rhs); pp = d/c
        P(f' {fam}: c-1={mp.nstr(c - 1, 5)}  p0-(1/2)L(chi_{FAM[fam]["D"]},2)={mp.nstr(pp - p0[fam], 5)}')
        for i in chk:
            fam_, z, k, U, y, T, _ = rows[i]
            P(f'   check {i} z={z}: c X_inf - log W = {mp.nstr(c*k*(U - pp/(2*mp.pi*y)) - T, 5)}')
        for i in quad:
            fam_, z, k, U, y, T, Wd = rows[i]
            _, mm, lst = Wd; s = mp.sqrt(mm)
            (uu, uv), ytab = lst[-1]
            bu = (mp.log(abs(m(Fr(uu)) + m(Fr(uv))*s)) - mp.log(abs(m(Fr(uu)) - m(Fr(uv))*s)))/(2*s)
            rest = T - m(Fr(ytab))*bu
            yv = (c*k*(U - pp/(2*mp.pi*y)) - rest)/bu
            P(f'   series {i} z={z}: unit exponent y = {mp.nstr(yv, 30)}   y - y_table = {mp.nstr(yv - m(Fr(ytab)), 5)}')
    ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
    with open(os.path.join(ROOT, 'data', 'anomalous', 'outside', 'leg_unit_arch.txt'), 'w') as fh: fh.write('\n'.join(out) + '\n')

if __name__ == '__main__':
    if '--certify' in sys.argv:
        L = certify()
        ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
        with open(os.path.join(ROOT, 'data', 'anomalous', 'outside', 'leg_unit_arch_certified.txt'), 'w') as fh: fh.write('\n'.join(L) + '\n')
    else: main()
