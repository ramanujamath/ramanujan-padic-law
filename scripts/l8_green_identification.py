#!/usr/bin/env python3
"""Checks for thm:L8green (sec/families.tex): the level-8 analogue of thm:A1.

L8 = (12,4,32): t = eta1^4 eta2^-10 eta4^2 eta8^4, x = t(1-12t+32t^2)/(1-32t^2)^2,
g = 2 F theta_q x = 2 f0^4 t cub (1-32t^2) x'(t) * (theta_q t)/t ... written via
f0^2 = theta_q t / (t cub), cub = 1-12t+32t^2 (closed form, valid on all of H).

(1) Laurent coefficients of g at u_- = 1/2 + i sqrt2/4 (contour integral):
    a_-3 = 0, a_-2 = 1/(8 sqrt2 pi^2), a_-1 = i a_-2 / Im(u_-).
(2) p0* defined by V(tau0) = 0 at the fixed point tau0 = i/(2 sqrt2) of W_8,
    with E_3, theta E_3 computed by the path integral of the closed form
    (tau0 lies on the boundary of convergence of the q-expansion of g):
    compare with L(chi_-4,2)/2 = G/2.
(3) With p0 = G/2: V(W_8 tau) = -V(tau) and V(gamma tau) = V(tau) for gamma in Gamma_0(8),
    path integrals avoiding the poles.
(4) V(tau) = -(1/(2 sqrt2)) (G_2(tau,u_-) - G_2(tau,u_+)) at test points,
    G_2(z,w) = sum_{Gamma_0(8)/+-1} Q_1(cosh d(z, gamma w)) (lattice sum, cut-off).
"""
import mpmath as mp, sys
mp.mp.dps = 30
E = {1: 4, 2: -10, 4: 2, 8: 4}
PI = mp.pi

def E2(tau):
    q = mp.exp(2j*PI*tau); s = 0; n = 1; qn = q
    while abs(qn) > mp.mpf(10)**(-mp.mp.dps-8):
        s += n*qn/(1-qn); n += 1; qn *= q
    return 1-24*s

def eta(tau):
    return mp.exp(2j*PI*tau/24)*mp.qp(mp.exp(2j*PI*tau))

def g(tau):
    t = mp.fprod([eta(d*tau)**e for d, e in E.items()])
    th = t*sum(e*d*E2(d*tau) for d, e in E.items())/24      # theta_q t
    cub = 1-12*t+32*t**2
    f02 = th/(t*cub)
    num = t*cub; den = (1-32*t**2)**2
    dnum = 1-24*t+96*t**2; dden = 2*(1-32*t**2)*(-64*t)
    xp = (dnum*den-num*dden)/den**2                          # dx/dt
    return 2*f02**2*t*cub*(1-32*t**2)*xp

def E3pair(tau):
    """E_3(tau) and theta E_3(tau) by integrating g upward from tau (vertical path)."""
    f3 = lambda s: g(tau+1j*s)*(1j*s)**2*1j
    f2 = lambda s: g(tau+1j*s)*(1j*s)*1j
    pts = [0, 0.05, 0.2, 0.6, 1.5, 4, mp.inf]
    I3 = mp.quad(f3, pts); I2 = mp.quad(f2, pts)
    return -((2j*PI)**3/2)*I3, (2j*PI)**2*I2

def V(tau, p0):
    e3, te3 = E3pair(tau)
    y = mp.im(tau)
    return mp.re(te3 + (e3-p0)/(2*PI*y))

def Q1(t):
    return t/2*mp.log((t+1)/(t-1))-1

def G2(z, w, T):
    """sum over Gamma_0(8)/+-1 of Q1(cosh d(z, gamma w)), cosh d <= T; tail correction 1/(6T)."""
    x, y = mp.re(z), mp.im(z); v = mp.im(w)
    s = mp.mpf(0)
    import math
    zf = complex(z); wf = complex(w); yf = float(y); vf = float(v)
    tot = 0.0
    C = int(math.sqrt(2*T*yf*vf)/ (8*vf)) + 2
    for c8 in range(0, C+1):
        c = 8*c8
        dmax = int(math.sqrt(2*T/(yf*vf)) + abs(c*wf.real) + 3) if c8 else 1
        for d in range(-dmax, dmax+1):
            if math.gcd(c, d) != 1: continue
            if c == 0 and d != 1: continue
            if c8 == 0:
                a, b0 = 1, 0
            else:
                # a d - b c = 1
                a = pow(d, -1, c) if c > 1 else 1
                b0 = (a*d-1)//c
            cw = c*wf+d
            # gamma_k = (a+kc, b0+kd; c, d): gamma_k w = (a w + b0)/(c w+d) + k
            g0 = (a*wf+b0)/cw
            im = vf/abs(cw)**2
            # cosh d = 1 + |z - g0 - k|^2/(2 y im)
            R2 = 2*yf*im*(T-1) - (zf.imag-g0.imag)**2
            if R2 < 0: continue
            R = math.sqrt(R2)
            k0 = math.ceil(zf.real-g0.real-R); k1 = math.floor(zf.real-g0.real+R)
            for k in range(k0, k1+1):
                cd = 1+abs(zf-g0-k)**2/(2*yf*im)
                if cd < 1+1e-12: continue
                tot += cd/2*math.log((cd+1)/(cd-1))-1
    return tot + 1/(6*T)

def coef(k, u, r):
    return mp.quad(lambda th: g(u+r*mp.exp(1j*th))*(r*mp.exp(1j*th))**(-k-1)*1j*r*mp.exp(1j*th),
                   [0, PI/2, PI, 3*PI/2, 2*PI])/(2j*PI)

if __name__ == '__main__':
    out = []
    def say(*a):
        s = ' '.join(str(x) for x in a); print(s); out.append(s); sys.stdout.flush()
    um = mp.mpf(1)/2+1j*mp.sqrt(2)/4; up = -mp.mpf(1)/6+1j*mp.sqrt(2)/12
    b = mp.im(um)
    a3, a2, a1 = [coef(k, um, mp.mpf('0.02')) for k in (-3, -2, -1)]
    pa2 = 1/(8*mp.sqrt(2)*PI**2)
    say('(1) a_-3 =', mp.nstr(a3, 5), ' a_-2 - 1/(8 sqrt2 pi^2) =', mp.nstr(a2-pa2, 5),
        ' a_-1 - i a_-2/b =', mp.nstr(a1-1j*pa2/b, 5))
    tau0 = 1j/(2*mp.sqrt(2))
    e3, te3 = E3pair(tau0); y0 = mp.im(tau0)
    p0s = mp.re(e3 + 2*PI*y0*te3)
    G = mp.catalan
    say('(2) p0* =', mp.nstr(p0s, 25), '  G/2 =', mp.nstr(G/2, 25), '  diff', mp.nstr(p0s-G/2, 5),
        '  Im parts', mp.nstr(mp.im(e3), 5), mp.nstr(mp.im(te3), 5))
    p0 = G/2
    W8 = lambda z: -1/(8*z)
    for tau in [mp.mpf('0.13')+0.5j, mp.mpf('-0.21')+0.62j]:
        v1 = V(tau, p0); v2 = V(W8(tau), p0)
        say('(3) tau =', mp.nstr(tau, 4), ' V(tau) =', mp.nstr(v1, 15), ' V(W8 tau)+V(tau) =', mp.nstr(v2+v1, 5))
        ga = lambda z: (z+0)/(8*z+1)    # (1 0; 8 1)
        v3 = V(ga(tau), p0)
        say('    V(gamma tau)-V(tau) for gamma=(1,0;8,1):', mp.nstr(v3-v1, 5))
    T = float(sys.argv[1]) if len(sys.argv) > 1 else 3e4
    for tau in [mp.mpf('0.13')+0.5j, mp.mpf('-0.21')+0.62j, 0.3+0.9j]:
        v1 = V(tau, p0)
        gm = G2(tau, um, T); gp = G2(tau, up, T)
        say('(4) tau =', mp.nstr(tau, 4), ' V =', mp.nstr(v1, 12), ' -(G2(u-)-G2(u+))/(2 sqrt2) =',
            '%.12f' % (-(gm-gp)/(2*float(mp.sqrt(2)))), ' diff %.2e' % (float(v1)+(gm-gp)/(2*float(mp.sqrt(2)))), ' (cut-off %g)' % T)
    open('data/anomalous/families/motz/l8_green_identification.txt', 'w').write('\n'.join(out)+'\n')
