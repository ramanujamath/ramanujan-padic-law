"""Step (B) at l = 5 and l = 11 for the family (10,3,9): the local terms c_l = e_l / rho_z.

For the four series z = 1/100, -1/2700, -1/24300 (l = 5) and z = 1/39204 (l = 11), Proposition prop:Bl511 reduces
c_l to one number: the trace s = tr(alpha_u alpha_tau) of the two CM endomorphisms on the common supersingular
reduction of E_u (t = -1/3, CM by Z[(1+sqrt(-3))/2] acting through alpha_u = sqrt(-3)) and E_tau (tau in Z_z meeting
u l-adically, alpha_tau = sqrt(D_tau)).  This script computes s by l-adic horizontal transport and evaluates c_l.

1. Picard-Fuchs.  f0 = eta(2t)^6 eta(3t) / (eta(t)^3 eta(6t)^2) = sum u_n t^n with u_n the (10,3,9) sequence, and
   t(1-t)(1-9t) f'' + (1-20t+27t^2) f' + (9t-3) f = 0   (d/dt; checked here on q-expansions).
   Its only singular points are the cusps t = 0, 1, 1/9, oo; t = -1/3 is an ordinary point.
2. CM eigenlines.  In the frame (omega, nabla_{d/dt} omega), with omega the class whose periods are (f0, tau f0), the
   second eigenline of the CM action at a CM point is spanned by nabla omega - lambda omega with
   lambda = f0'/f0 + tau'/(2 i Im tau)  (the E2* value).  lambda lies in Q(t(tau)); it is computed at 320 digits and
   recognized by lindep (the relation is checked to 1e-310).  At u: lambda_u = 3/2.
3. l-adic transport.  The local solutions phi_A, phi_B of the PF equation at t = -1/3 (phi_A = 1 + O(s), phi_B = s + O(s^2),
   s = t + 1/3) converge on the residue disc and give horizontal coordinates.  With J_P = Pi_omega - Pi_V at a CM point P
   (J_P = alpha_P / sqrt(D_P)), the Tate coordinate of the transported class is (1/2) tr(J_u J_tau) and
   s^2 = D_u D_tau tr(J_u J_tau)^2, computed in Q_l(t(tau)) to precision l^36 and recognized as a rational number.
4. c_l = -ord_l(t_tau - t_u) * B * u2 / u1 with u2 = s / (2 sqrt(-3) sqrt(D_tau)) == 1, u1 == 1 mod the prime above l,
   so |c_l| = 2 c B |z| ord |s| / (3 |D| sqrt(-3 P(z)/D)) and c_l == -ord B (mod l) fixes the sign.

Requires mpmath and cypari2.  Usage: python3 b_local_5_11.py   -> data/anomalous/b_local/b_local_5_11.json
"""
import os, json
from fractions import Fraction as Fr
from math import comb, isqrt
import mpmath as mp
import cypari2

pari = cypari2.Pari(); pari.allocatemem(10 ** 9); pari.set_real_precision(340)
mp.mp.dps = 320
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'data', 'anomalous', 'b_local')
A_, C_ = 10, 9
# (z, B, l, ord_l W_z) from scripts/g1z_padic_check.py SERIES
CASES = [(Fr(1, 100), 16, 5, Fr(-1)), (Fr(-1, 2700), 1976, 5, Fr(4)), (Fr(-1, 24300), 22568, 5, Fr(-8)),
         (Fr(1, 39204), 9520, 11, Fr(1, 2))]
TU, DU = Fr(-1, 3), -3
PF = ([Fr(0), Fr(1), Fr(-10), Fr(9)], [Fr(1), Fr(-20), Fr(27)], [Fr(-3), Fr(9)])  # p2, p1, p0 in t


def E(q, k):
    p = mp.mpf(1); n = 1
    while True:
        term = q ** (k * n)
        if abs(term) < mp.mpf(10) ** (-mp.mp.dps - 5): return p
        p *= 1 - term; n += 1


def tfun(tau):
    q = mp.exp(2j * mp.pi * tau); return q * E(q, 1) ** 4 * E(q, 6) ** 8 / (E(q, 2) ** 8 * E(q, 3) ** 4)


def f0(tau):
    q = mp.exp(2j * mp.pi * tau); return E(q, 2) ** 6 * E(q, 3) / (E(q, 1) ** 3 * E(q, 6) ** 2)


def lam_at(tau):
    dt = mp.diff(tfun, tau); df = mp.diff(f0, tau)
    return (df / dt) / f0(tau) + (1 / dt) / (2j * mp.im(tau))


def solve_tau(r):
    tau = mp.log(r) / (2j * mp.pi)
    for _ in range(300):
        st = (tfun(tau) - r) / mp.diff(tfun, tau); tau -= st
        if abs(st) < mp.mpf(10) ** (-mp.mp.dps + 15): return tau
    raise RuntimeError('Newton did not converge')


def check_pf():
    """f0(t) = sum u_n t^n and the PF equation, on q-expansions to O(q^120)."""
    pari('Tq=q*eta(q+O(q^120))^4*eta(q^6+O(q^120))^8/(eta(q^2+O(q^120))^8*eta(q^3+O(q^120))^4)')
    pari('Fq=eta(q^2+O(q^120))^6*eta(q^3+O(q^120))/(eta(q+O(q^120))^3*eta(q^6+O(q^120))^2)')
    pari('Ft=subst(Fq,q,serreverse(Tq))')
    u = [Fr(1), Fr(3)]
    for n in range(1, 118): u.append(((A_ * n * n + A_ * n + 3) * u[n] - C_ * n * n * u[n - 1]) / (n + 1) ** 2)
    ok_u = all(Fr(str(pari(f'polcoef(Ft,{n},q)'))) == u[n] for n in range(118))
    res = pari('q*(1-q)*(1-9*q)*deriv(deriv(Ft,q),q)+(1-20*q+27*q^2)*deriv(Ft,q)+(9*q-3)*Ft')
    ok_pf = all(pari(f'polcoef({res},{n},q)') == 0 for n in range(110))
    return ok_u, ok_pf


def local_solutions(N):
    def shift(p):
        out = [Fr(0)] * len(p)
        for k, a in enumerate(p):
            for j in range(k + 1): out[j] += a * comb(k, j) * TU ** (k - j)
        return out
    p2, p1, p0 = (shift(p) for p in PF)
    sols = []
    for init in [(Fr(1), Fr(0)), (Fr(0), Fr(1))]:
        a = [init[0], init[1]] + [Fr(0)] * N
        for n in range(N):
            tot = sum(c * (n - k + 2) * (n - k + 1) * a[n - k + 2] for k, c in enumerate(p2) if k > 0 and n - k + 2 >= 0)
            tot += sum(c * (n - k + 1) * a[n - k + 1] for k, c in enumerate(p1) if n - k + 1 >= 0)
            tot += sum(c * a[n - k] for k, c in enumerate(p0) if n - k >= 0)
            a[n + 2] = -tot / (p2[0] * (n + 2) * (n + 1))
        sols.append(a[:N])
    return sols


def disc_of(tau):
    tr_, ti_ = mp.nstr(mp.re(tau), 310), mp.nstr(mp.im(tau), 310)
    a, b, c = [int(x) for x in pari(f'lindep([({tr_}+I*({ti_}))^2,({tr_}+I*({ti_})),1])')]
    return b * b - 4 * a * c


def main(prec=36, N=260):
    ok_u, ok_pf = check_pf()
    tu = mp.mpf(1) / 2 + 1j / (2 * mp.sqrt(3))
    lam_u = lam_at(tu)
    assert abs(tfun(tu) + mp.mpf(1) / 3) < mp.mpf(10) ** -300 and abs(lam_u - mp.mpf(3) / 2) < mp.mpf(10) ** -300
    sols = local_solutions(N)
    out = {'f0_is_sum_u_n_t^n': bool(ok_u), 'pf_checked': bool(ok_pf), 'lambda_u': '3/2', 'series': []}
    for z, B, l, target in CASES:
        num, den = z.numerator, z.denominator
        P = 1 - 4 * A_ * z + 16 * C_ * z * z
        pol = pari(f'{den}*t*(1-t)*(1-9*t)-({num})*(1-9*t^2)^2')
        rec = {'z': str(z), 'l': l, 'B': B, 'ord_l_W': str(target), 'pairs': []}
        for F in pari.factor(pol)[0]:
            deg = int(pari.poldegree(F))
            co = [int(pari.polcoef(F, k)) for k in range(deg, -1, -1)]
            r = sorted(mp.polyroots(co, maxsteps=800, extraprec=1000), key=abs)[0]
            tau = solve_tau(r); r = tfun(tau); lt = lam_at(tau); D = disc_of(tau)
            vec = [lt] + [r ** k for k in range(deg)]
            sv = '[' + ','.join(f'({mp.nstr(mp.re(v), 310)})+I*({mp.nstr(mp.im(v), 310)})' for v in vec) + ']'
            dep = [int(x) for x in pari(f'lindep({sv})')]
            R = [Fr(-dep[k + 1], dep[0]) for k in range(deg)]
            err = abs(sum(mp.mpf(c.numerator) / c.denominator * r ** k for k, c in enumerate(R)) - lt)
            assert err < mp.mpf(10) ** -300, err
            for h in pari.factorpadic(F, l, prec)[0]:
                k = int(pari.poldegree(h)); h = pari(h) / pari.pollead(h)
                hy = pari(f'subst({h},t,y)'); root = pari(f'Mod(y,{hy})')
                v = int(pari(f'valuation(norm(Mod(y,{hy})+1/3),{l})'))
                if v < k: continue          # this l-adic root does not meet t = -1/3
                ordl = Fr(v, k)
                s = root + pari('1/3'); A = B_ = Ad = Bd = pari(0); sp = pari(1)
                for n in range(N - 1):
                    A += pari(str(sols[0][n])) * sp; B_ += pari(str(sols[1][n])) * sp
                    Ad += pari(str(sols[0][n + 1] * (n + 1))) * sp; Bd += pari(str(sols[1][n + 1] * (n + 1))) * sp
                    sp *= s
                lam_t = sum(pari(str(c)) * root ** kk for kk, c in enumerate(R))
                Dg = pari('[1,0;0,-1]'); Mu = pari('[1,-3/2;0,1]')
                Mt = pari.matrix(2, 2, [A, Ad - lam_t * A, B_, Bd - lam_t * B_])
                tr2 = pari.lift(pari.trace(Mu * Dg * Mu ** -1 * Mt * Dg * Mt ** -1) ** 2)
                tr2 = Fr(str(pari.bestappr(tr2)))
                s2 = DU * D * tr2; sabs = isqrt(s2.numerator)
                assert s2.denominator == 1 and sabs * sabs == s2.numerator and 4 * abs(DU * D) - s2 > 0
                Q2 = -3 * P / D; Q = Fr(isqrt(Q2.numerator), isqrt(Q2.denominator)); assert Q * Q == Q2
                cabs = 2 * C_ * B * abs(z) * ordl * sabs / (3 * abs(D) * Q)
                sign = 1 if (cabs + ordl * B).numerator % l == 0 else -1   # c_l == -ord*B (mod l)
                assert (sign * cabs + ordl * B).numerator % l == 0 and (-sign * cabs + ordl * B).numerator % l != 0
                c = sign * cabs
                rec['pairs'].append({'factor': str(F), 'D_tau': D, 'lambda_tau': [str(x) for x in R],
                                     'ord_l(t_tau+1/3)': str(ordl), 'trJJ^2': str(tr2), '|s|': sabs,
                                     'n=4|D_u D_tau|-s^2': int(4 * abs(DU * D) - s2), 'c_l': str(c),
                                     'matches_ord_l_W': c == target})
        out['series'].append(rec)
        print(z, l, [(p['D_tau'], p['|s|'], p['c_l'], p['matches_ord_l_W']) for p in rec['pairs']])
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'b_local_5_11.json'), 'w') as fh: json.dump(out, fh, indent=1)


if __name__ == '__main__':
    main()
