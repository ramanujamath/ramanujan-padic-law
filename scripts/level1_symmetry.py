"""Symmetries of the level-one regulator R(h1), h1 = E6/E4^{1/2} (notes, Proposition 4.5 and Section 9).

1. The elementary identity in the proof of Proposition 4.5 (symbolic, sympy).
2. R(h1)(-1/tau0) = -X(tau0) at the eleven CM points, with R(h1) at -1/tau0 computed by integrating the Eichler integral along the
   straight path from -1/tau0 to i and up the imaginary axis (branch of E4^{1/2} positive on the axis); prints min |E4| on the path.
3. Psi = R(h1)/rho, rho = E6/E4^{3/2}, is invariant under ST, TS, (ST)^2 at two test points.
Usage: python3 level1_symmetry.py            (about a minute; needs mpmath, sympy)
"""
import json, os
import mpmath as mp
import sympy as sp

here = os.path.dirname(os.path.abspath(__file__))
NT = 600
SIG3 = [0] + [sum(d**3 for d in range(1, n + 1) if n % d == 0) for n in range(1, NT)]
SIG5 = [0] + [sum(d**5 for d in range(1, n + 1) if n % d == 0) for n in range(1, NT)]
I = mp.mpc(0, 1)


def elementary_identity():
    x, y = sp.symbols('x y', positive=True)
    tau = x + sp.I*y; r = x**2 + y**2
    A = lambda W: W**3/3 - x*W**2 + r*W - 1/W + x/W**2 - r/(3*W**3)
    rest = (sp.pi**2/90*(y**2 + y**2/r**2) - sp.pi**2*(1 + r)/(90*y)
            - sp.re(sp.expand(2*sp.pi**2*sp.I*(A(sp.I) - A(tau))/y))/120)
    ok = sp.simplify(sp.expand(rest)) == 0
    print(f"[{'PASS' if ok else 'FAIL'}] elementary identity of Proposition 4.5")


def E46(w):
    q = mp.exp(2j*mp.pi*w); qn = mp.mpc(1); e4 = mp.mpc(1); e6 = mp.mpc(1)
    for n in range(1, NT):
        qn *= q; e4 += 240*SIG3[n]*qn; e6 -= 504*SIG5[n]*qn
        if abs(qn)*n**5 < mp.mpf(10)**(-mp.mp.dps - 5): break
    return e4, e6


def R_and_rho(tp, K=300):
    """R(h1)(tp) by the Eichler integral along [tp, i] + [i, i oo), and rho(tp), same branch; also min |E4| on [tp, i]."""
    y = tp.imag; tb = mp.conj(tp)
    seg = lambda u: I + (tp - I)*u
    track = []; prev = None; mn = mp.inf
    for k in range(K + 1):
        e4, e6 = E46(seg(mp.mpf(k)/K)); s = mp.sqrt(e4); mn = min(mn, abs(e4))
        if prev is not None and abs(s - prev) > abs(s + prev): s = -s
        track.append((e4, e6, s)); prev = s
    def hseg(u):
        e4, e6 = E46(seg(u)); s = mp.sqrt(e4); ref = track[int(round(u*K))][2]
        if abs(s - ref) > abs(s + ref): s = -s
        return e6/s
    Q = lambda w: (w - tp)*(w - tb)
    I1 = -mp.quad(lambda u: (hseg(u) - 1)*Q(seg(u))*(tp - I), mp.linspace(0, 1, 9))
    def hax(v):
        e4, e6 = E46(mp.mpc(0, v)); return e6/mp.sqrt(e4)
    I2 = mp.quad(lambda v: (hax(v) - 1)*Q(mp.mpc(0, v))*1j, [1, 2, 4, mp.inf])
    R = mp.pi**2/90*y**2 - 62*mp.zeta(3)/(240*mp.pi*y) + mp.re(2*mp.pi**2*1j*(I1 + I2)/y)/120
    e4, e6, s = track[-1]
    return R, e6/(s*e4), mn


def cm_oddness():
    mp.mp.dps = 25
    dX = json.load(open(os.path.join(here, '..', 'data', 'level1_deltaX.json')))
    worst = 0; mnall = mp.inf
    for d in [7, 8, 11, 12, 16, 19, 27, 28, 43, 67, 163]:
        t0 = mp.mpc(0 if d % 4 == 0 else 0.5, mp.sqrt(d)/2)
        R, _, mn = R_and_rho(-1/t0)
        worst = max(worst, abs(R/mp.mpf(dX[str(d)]['X']) + 1)); mnall = min(mnall, mn)
    print(f"[{'PASS' if worst < 1e-20 else 'FAIL'}] R(h1)(-1/tau0) = -X(tau0) at 11 CM points (max rel. error {mp.nstr(worst, 3)}; min |E4| on paths {mp.nstr(mnall, 3)})")


def psi_invariance():
    mp.mp.dps = 20; worst = 0
    for tau in [mp.mpc(0.1, 1.1), mp.mpc(-0.2, 1.3)]:
        R1, r1, _ = R_and_rho(tau)
        for g in [lambda t: -1/(t + 1), lambda t: -1/t + 1, lambda t: -1/(-1/(t + 1) + 1)]:
            R2, r2, _ = R_and_rho(g(tau))
            worst = max(worst, abs(R2/r2 - R1/r1)/abs(R1/r1))
    print(f"[{'PASS' if worst < 1e-12 else 'FAIL'}] Psi = R(h1)/rho invariant under ST, TS, (ST)^2 at two points (max rel. diff {mp.nstr(worst, 3)})")


if __name__ == '__main__':
    elementary_identity()
    cm_oddness()
    psi_invariance()
