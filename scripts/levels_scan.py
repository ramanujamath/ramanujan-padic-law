"""Scan for rational Ramanujan-Sato series sum_k s(k)(k+lambda) x0^k = V, s(k) = binom(2k,k) u(k), where u satisfies
Zagier's recurrence (k+1)^2 u(k+1) = (a k^2 + a k + b) u(k) - c k^2 u(k-1) (Chan-Cooper's levels).
Method: guess the order-3 operator L of F = sum s(k) x^k, Frobenius solutions, mirror map q(x), tau = log q/(2 pi i);
at CM points tau (Re tau in {0, 1/2}, (Im tau)^2 rational) with rational x0, lambda = -x0 F'/F + x0/(2 pi y theta x).
Usage: python3 levels_scan.py a b c level   (scans Re tau in {0, 1/2}, (Im tau)^2 = n/m with m | 4*level)"""
import sys, itertools
from fractions import Fraction as Fr
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2 * 10 ** 9); pari.set_real_precision(80)

def seq(a, b, c, K):
    u = [Fr(1), Fr(b)]
    for k in range(1, K):
        u.append(((a*k*k + a*k + b)*u[k] - c*k*k*u[k-1]) / Fr((k+1)**2))
    from math import comb
    return [int(comb(2*k, k)*u[k]) for k in range(K)]

def guess_ode(s, r=3, deg=3):
    # L = sum_{i<=r} x^i P_i(theta), P_i(t) = sum_j p_ij t^j ; coefficient of x^n: sum_i P_i(n-i) s(n-i) = 0
    N = len(s); rows = []
    for n in range(N):
        row = []
        for i in range(r + 1):
            for j in range(deg + 1):
                row.append(0 if n - i < 0 else (n - i)**j * s[n - i])
        rows.append(row)
    M = pari.matrix(len(rows), len(rows[0]), [v for row in rows for v in row])
    ker = pari.matker(M)
    if len(ker) != 1: raise ValueError('kernel dim %d' % len(ker))
    if len(ker) == 0: raise ValueError('none')
    v = [Fr(int(pari.numerator(x)), int(pari.denominator(x))) for x in ker[0]]
    P = [v[i*(deg+1):(i+1)*(deg+1)] for i in range(r + 1)]
    lead = P[0][deg]; P = [[x/lead for x in p] for p in P]
    return P

def setup(a, b, c, K=1500):
    s = seq(a, b, c, K)
    for r in (1, 2, 3, 4):
        try: P = guess_ode(s[:80], r=r); break
        except ValueError: continue
    assert P[0] == [0, 0, 0, 1], P[0]
    ev = lambda p, t: sum(cf*t**j for j, cf in enumerate(p))
    dv = lambda p, t: sum(j*cf*t**(j-1) for j, cf in enumerate(p) if j)
    g = [Fr(0)]
    for n in range(1, K):
        tot = dv(P[0], n)*s[n]
        for i in range(1, len(P)):
            if n - i >= 0: tot += ev(P[i], n-i)*g[n-i] + dv(P[i], n-i)*s[n-i]
        g.append(-tot/ev(P[0], n))
    pari(f'S = {s}~; Gv = [{",".join(f"{x.numerator}/{x.denominator}" for x in g)}]~;')
    for d in ('F0(x) = subst(Pol(Vecrev(S), \'X), \'X, x)', 'F0p(x) = subst(deriv(Pol(Vecrev(S), \'X), \'X), \'X, x)',
              'G0(x) = subst(Pol(Vecrev(Gv), \'X), \'X, x)', 'G0p(x) = subst(deriv(Pol(Vecrev(Gv), \'X), \'X), \'X, x)'):
        pari(d)
    pari('tauof(x) = (log(x) + G0(x)/F0(x))/(2*Pi*I);')
    pari('thx(x) = 1/(1/x + (G0p(x)*F0(x) - G0(x)*F0p(x))/F0(x)^2);')
    return s, P

def radius(s):
    return float(abs(pari(f'{s[-2]}/{s[-1]}')))

def x_of_tau(tau, guess):
    x = pari(guess)
    for _ in range(60):
        f = pari('tauof')(x) - tau
        x1 = x - f*2*pari('Pi')*pari('I')*pari('thx')(x)
        if abs(x1 - x) < 1e-70: x = x1; break
        x = x1
    return x

if __name__ == '__main__':
    a, b, c, ell = map(int, sys.argv[1:5])
    ms = [m for m in range(1, 4*ell + 1) if (4*ell) % m == 0]
    s, P = setup(a, b, c)
    R = radius(s); print('ODE P_i:', [[str(x) for x in p] for p in P], ' radius ~', R)
    found = {}
    # scan x0 on both signs: walk tau along Re tau = 0 or 1/2, i.e. x real; invert numerically over a grid of y, then
    # test rationality. Instead scan tau = re + i sqrt(n/m) directly.
    for re in (0, Fr(1, 2)):
        for m in ms:
            for n in range(1, 2000):
                y2 = Fr(n, m)
                if y2.denominator != m: continue
                y = float(y2)**0.5
                q = abs(pari(f'exp(-2*Pi*{y})'))
                if q > 0.8*R: continue
                if q < 1e-30: break
                tau = pari(f'{re} + I*sqrt({y2})')
                x0 = x_of_tau(tau, f'{"-" if re else ""}{float(q)}')
                if abs(pari('imag')(x0)) > 1e-40: continue
                xr = pari('real')(x0); xa = pari('bestappr')(xr, 10**14)
                if abs(xr - xa) > 1e-50: continue
                key = str(xa)
                if key in found: continue
                lam = -xr*pari('F0p')(xr)/pari('F0')(xr) + xr/(2*pari('Pi')*pari(f'sqrt({y2})')*pari('thx')(xr))
                la = pari('bestappr')(lam, 10**12)
                V = xr*pari('F0')(xr)/(2*pari('Pi')*pari(f'sqrt({y2})')*pari('thx')(xr))
                V2 = pari('bestappr')((V*pari('Pi'))**2, 10**30)
                ok = abs(lam - la) < 1e-45 and abs((V*pari('Pi'))**2 - V2) < 1e-40
                found[key] = (str(re), str(y2), key, str(la) if ok else '?', str(V2) if ok else '?')
                print(found[key], flush=True)
