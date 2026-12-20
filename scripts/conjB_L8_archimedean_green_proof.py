"""Checks for thm:L8archgreen (sec/digits.tex): the L8 archimedean integral is a twisted higher Green function.

Notation: A = 2E_2(2tau) - E_2(tau); t = 8(eta(2tau)/eta(tau))^12, u = t^2; z = 4u/(1+u)^2; s = 2t/(1+t^2) = sqrt z;
Phi = Gs(s(tau))/A(tau), Gs(s) = int_0^1 K(v)(1+sv)^(-1/2) dv; g = -(1/8) A (eta^8/eta_2^4) t(1-t)/(1+t)^2;
w = 1 + i/sqrt2; Gamma_A = {gamma in Gamma_0(2): b + c/2 even}, chi_B = (-1)^(c/2);
L(tau) = sum_{delta in Gamma_A/+-1} chi_B(delta) Q_1(cosh d(tau, delta w));  R(tau) = Im[Phi' + i Phi/y]/(pi sqrt2).
Checks: (1) F(z(tau)) = A(tau); (2) A^2 = eta^16/eta_2^8 + 64 eta_2^16/eta^8; (3) g = D^3 Phi (D = (1/2 pi i) d/dtau);
(4) g|_4 iota = g, iota(tau) = (2tau-3)/(2tau-2); (5) eta^8/eta_2^4 (w) = +A(w)/sqrt2, t(w) = -1;
(6) eta(tau)^4 eta(2tau)^4 has character chi_A on Gamma_0(2) (trivial on Gamma_A); (7) symbolic: R_2R_0 Q_1 kernel,
R_2R_0 Im[Psi'+iPsi/y] = 2i Psi''', Delta Im[...] = -2 Im[...]; (8) L = R and the W_2-antisymmetry at sample points;
(9) the N=3 normalization b zA/(c Dz) = sqrt6 (u(tau_0) = (3-2sqrt2)^2); (10) the same normalization sqrt(2N) at N = 5, 9, 11, 29; (11) the weakly holomorphic input f = eta(2tau)^4/eta(4tau)^8 = q^-1 + O(1) in M^!_{-2}(Gamma_0(4)) for cor:L8archalg.
Run: python3 scripts/conjB_L8_archimedean_green_proof.py   (needs mpmath, numpy, sympy; a few minutes)."""
import math
import numpy as np
import sympy as sp
from mpmath import mp, mpf, mpc, exp, pi, sqrt, qp, nsum, inf, catalan, binomial, diff, im, hyp3f2, j as I
mp.dps = 25
ok = True
def chk(name, good, info=''):
    global ok
    ok &= bool(good); print(f'{name:62s} {"ok" if good else "FAIL"} {info}')
def eta(t):
    q = exp(2*pi*I*t); return exp(2*pi*I*t/24)*qp(q)
def E2(t):
    q = exp(2*pi*I*t); return 1-24*nsum(lambda n: n*q**n/(1-q**n), [1, inf])
A = lambda t: 2*E2(2*t)-E2(t)
tt = lambda t: 8*(eta(2*t)/eta(t))**12
s = lambda t: 2*tt(t)/(1+tt(t)**2)
z = lambda t: s(t)**2
M = 400
mu = [2*catalan, mpf(1)]
for m in range(1, M): mu.append((m*m*mu[m-1]+1)/mpf(m+1)**2)
gc = [binomial(-0.5, m)*mu[m] for m in range(M)]
Gs = lambda x: sum(gc[m]*x**m for m in range(M))
Phi = lambda t: Gs(s(t))/A(t)
g = lambda t: -A(t)*(eta(t)**8/eta(2*t)**4)*tt(t)*(1-tt(t))/(1+tt(t))**2/8
small = mpf(10)**-18
for t in [I*sqrt(mpf(3)/2), mpc(0.13, 1.05)]:
    chk(f'(1) F(z(tau)) = A(tau) at {mp.nstr(t,4)}', abs(hyp3f2(0.25, 0.5, 0.75, 1, 1, z(t))-A(t)) < small)
    chk(f'(2) A^2 = eta^16/eta2^8 + 64 eta2^16/eta^8 at {mp.nstr(t,4)}', abs(A(t)**2-eta(t)**16/eta(2*t)**8-64*eta(2*t)**16/eta(t)**8) < small)
    chk(f'(3) g = D^3 Phi at {mp.nstr(t,4)}', abs(g(t)-diff(Phi, t, 3)/(2*pi*I)**3) < mpf(10)**-12)
for t in [mpc(0.3, 0.9), mpc(0.6, 0.5)]:
    it = (2*t-3)/(2*t-2); jj = (2*t-2)/sqrt(2)
    chk(f'(4) g|iota = g at {mp.nstr(t,4)}', abs(g(it)/jj**4/g(t)-1) < small)
w = mpc(1, 1/sqrt(2))
chk('(5) eta^8/eta2^4(w) = A(w)/sqrt2 and t(w) = -1', abs((eta(w)**8/eta(2*w)**4)/(A(w)/sqrt(2))-1) < small and abs(tt(w)+1) < small)
F4 = lambda t: eta(t)**4*eta(2*t)**4; t = mpc(0.1, 0.8)
for (a, b, c, d) in [(1, 0, 2, 1), (1, 1, 2, 3), (1, 1, 0, 1)]:
    gt = (a*t+b)/(c*t+d); r = F4(gt)/((c*t+d)**4*F4(t)); chiA = (-1)**((b+c//2) % 2)
    chk(f'(6) eta^4 eta2^4 | {(a,b,c,d)} = chi_A = {chiA:+d}', abs(r-chiA) < small)
x, y, uu, vv = sp.symbols('x y u v', real=True)
dt = lambda f: (sp.diff(f, x)-sp.I*sp.diff(f, y))/2
R0 = lambda f: 2*sp.I*dt(f); R2 = lambda f: 2*sp.I*dt(f)+2*f/y
cs = 1+((x-uu)**2+(y-vv)**2)/(2*y*vv); Q1s = cs/2*sp.log((cs+1)/(cs-1))-1
tau = x+sp.I*y; ws = uu+sp.I*vv
kern = -2*(ws-sp.conjugate(ws))**2/((tau-ws)**2*(tau-sp.conjugate(ws))**2)
val = {x: 0.3, y: 1.1, uu: -0.2, vv: 0.6}
chk('(7a) R_2R_0 Q_1(cosh d(tau,w)) = -2(w-wbar)^2/((tau-w)^2(tau-wbar)^2)', abs(complex(sp.N((R2(R0(Q1s))-kern).subs(val)))) < 1e-12)
aa = sp.Rational(3, 7)+sp.I*sp.Rational(2, 5); Psi = sp.exp(aa*tau)
Wf = ((sp.diff(Psi, x)+sp.I*Psi/y)-sp.conjugate(sp.diff(Psi, x)+sp.I*Psi/y))/(2*sp.I)
chk('(7b) R_2R_0 Im[Psi\'+iPsi/y] = 2i Psi\'\'\'', abs(complex(sp.N((R2(R0(Wf))-2*sp.I*sp.diff(Psi, x, 3)).subs({x: 0.37, y: 0.81})))) < 1e-12)
lap = -y**2*(sp.diff(Wf, x, 2)+sp.diff(Wf, y, 2))
chk('(7c) Delta Im[Psi\'+iPsi/y] = -2 Im[...]', abs(complex(sp.N((lap+2*Wf).subs({x: 0.37, y: 0.81})))) < 1e-12)
Q1 = lambda c: 0.5*c*np.log((c+1)/(c-1))-1
def Lsum(t0, T=4000):
    te = 1j/math.sqrt(2); y0 = t0.imag; x0 = t0.real; tot = 0.0
    def orbit(wp, sb, sc):
        yw = wp.imag; xw = wp.real-x0; val = (T-1)*2*y0*yw-(y0-yw)**2
        if val < 0: return 0.0
        Rr = math.sqrt(val); n = np.arange(math.floor(-xw-Rr), math.ceil(-xw+Rr)+1)
        ch = 1+((xw+n)**2+(y0-yw)**2)/(2*y0*yw); m = (ch <= T) & (ch > 1+1e-12); q = Q1(ch[m])
        alt = np.where(n[m] % 2 == 0, 1.0, -1.0)
        return 0.5*(sb*q.sum()-sc*(q*alt).sum())
    tot += orbit(te, 1, 1); c = 2; ye = te.imag
    while y0*c*c*ye/2 <= 2*T:
        dmax = int(math.sqrt(4*T*ye/y0)+2+abs(x0)*c)
        for d in range(-dmax, dmax+1):
            if math.gcd(c, d) != 1: continue
            a = pow(d, -1, c); b = (a*d-1)//c
            tot += orbit((a*te+b)/(c*te+d), (-1)**((c//2) % 2), (-1)**(b % 2))
        c += 2
    return tot   # = sum over chi_A(gamma) = -1 of chi_B(gamma) Q_1(tau, gamma tau_e) = L(tau)
Rf = lambda t: float(im(diff(Phi, t)+I*Phi(t)/t.imag)/(pi*sqrt(2)))
for t in [I*sqrt(mpf(3)/2), mpc(0.31, 0.97), mpc(-0.2, 1.4)]:
    Lv, Rv = Lsum(complex(t)), Rf(t)
    chk(f'(8) L = R at {mp.nstr(t,4)}', abs(Lv-Rv) < 2e-6, f'({Lv:.9f}, {Rv:.9f})')
t = mpc(0.07, 1.6); tw = -1/(2*t)
chk('(8) L(W_2 tau) = -L(tau), R(W_2 tau) = -R(tau)', abs(Lsum(complex(tw))+Lsum(complex(t))) < 2e-6 and abs(Rf(tw)+Rf(t)) < 1e-15)
t0 = I*sqrt(mpf(3)/2); Dz = diff(z, t0)/(2*pi*I)
chk('(9) (b/c) zA/Dz = sqrt6 at tau_0 (b=8, c=2sqrt3)', abs(8*z(t0)*A(t0)/(2*sqrt(3)*Dz)-sqrt(6)) < small)
uu0 = 64*(eta(2*t0)/eta(t0))**24
chk('(9) u(tau_0) = (3-2sqrt2)^2', abs(uu0-(3-2*sqrt(2))**2) < small)
from mpmath import rf
for N, a, b, zz in [(5, 1, 10, mpf(1)/81), (9, 3, 40, mpf(1)/49**2), (11, 19, 280, mpf(1)/99**2), (29, 1103, 26390, mpf(1)/99**4)]:
    An = lambda n: rf(mpf(1)/4, n)*rf(mpf(1)/2, n)*rf(mpf(3)/4, n)/rf(1, n)**3
    c = pi*sum((a+b*n)*An(n)*zz**n for n in range(60))
    tN = I*sqrt(mpf(N)/2); DzN = diff(z, tN)/(2*pi*I)
    chk(f'(10) z(tau_N) = z_N and (b/c) zA/Dz = sqrt(2N), N={N} (numerical only)', abs(z(tN)-zz) < small and abs(b*z(tN)*A(tN)/(c*DzN)-sqrt(2*N)) < mpf(10)**-15)
f4 = lambda t: eta(2*t)**4/eta(4*t)**8
t = mpc(0.17, 0.43)
for (a, b, c, d) in [(1, 1, 0, 1), (1, 0, 4, 1), (3, -1, 4, -1)]:
    chk(f'(11) eta(2t)^4/eta(4t)^8 |_(-2) {(a,b,c,d)} = itself (Gamma_0(4))', abs(f4((a*t+b)/(c*t+d))*(c*t+d)**2/f4(t)-1) < small)
def etaorder(N, r, dd):
    from math import gcd
    return mpf(N)/24*sum(gcd(dd, dl)**2*rd/mpf(gcd(dd, N//dd)*dd*dl) for dl, rd in r.items())
ords = [etaorder(4, {2: 4, 4: -8}, dd) for dd in (4, 1, 2)]
chk('(11) its orders at the cusps oo, 0, 1/2 are -1, 0, 0 (so q^-1 + O(1), no other poles)', ords == [-1, 0, 0], str([int(o) for o in ords]))
print('ALL OK' if ok else 'SOME CHECK FAILED')
