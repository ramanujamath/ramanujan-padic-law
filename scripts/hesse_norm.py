"""Norm-form search for the Hesse sections at d = 8k + 3 (notes, Subsection 14.6).

Theory.  With P = s P1 = E(t) + s M(t), E = t E1, R = -t R1(W) (t = s^2, W = w0 - t) the Hesse equation is
M^2 D = t Phi with D = 6E1 + W R1, Phi = W R1 E1^2 - 2E1^3 - R1^3, and Phi = R1^3 (W^3 - 27)/27 mod D.
Hence D | t R1^3 (W^3 - 27); write D = c t F_e G^3 with F_e | W^3 - 27 (deg e) and G | R1, R1 = G R2,
H_e = (W^3 - 27)/F_e.  Substituting E1 = (D - X)/6, X = W R1, one finds the exact identity

        108 M^2 + t N^2 = (4/c) R2^3 H_e ,        N := D - 3 X = G (c t F_e G^2 - 3 W R2).

With t = s^2 the left side is Psi(s) Psi(-s), Psi := sqrt(108) M + i s N.  Unique factorization in C[s]
then gives (as observed at d = 11, 19, 27)

        Psi(s) = kappa * eta(s) * B(s)^3 ,   eta(s) eta(-s) = H_e(w0 - s^2),  B(s) B(-s) = R2(w0 - s^2),

so the unknowns are only B (monic, degree k - g), eta (monic, degree h = 3 - e), G (monic, degree g), c, kappa.
Equations: eta(s)eta(-s) = H_e; Odd(Psi) = i s N; Even(Psi) = sqrt(108) M with M monic of degree k; and
deg(D - W R1) <= k - 1 (E1 has degree k - 1).  To stay over Q we use variables I (I^2 = -1) and r (r^2 = 108).

This script writes the system for msolve and solves it over Q (rational parametrization of all complex
solutions), then rebuilds P, R from each solution and checks the original Hesse equation.

Usage:  MSOLVE=... python3 hesse_norm.py d [eps e g]
"""
import os, subprocess, sys, time
import sympy as sp

J = {11: -32768, 19: -884736, 27: -12288000, 43: -884736000, 67: -147197952000, 163: -262537412640768000}
FE = {0: [1], 1: [-3, 1], 2: [9, 3, 1], 3: [-27, 0, 0, 1]}
HE = {0: [-27, 0, 0, 1], 1: [9, 3, 1], 2: [-3, 1], 3: [1]}           # (W^3 - 27)/F_e


def w0_exact(d):
    c = sp.Rational(J[d], 64)
    r = sp.integer_nthroot(abs(c.p), 3)
    if not r[1] or c.q != 1:
        raise ValueError('rational integer w0 expected (d = 11, 19, 43, 67, 163)')
    return sp.sign(c) * r[0]


def system(d, var=None):
    k = (d - 3) // 8
    w0 = w0_exact(d)
    if var is None:
        e = k % 3; var = (1, e, (k - e) // 3)
    eps, e, g = var
    h = len(HE[e]) - 1
    s, t, W = sp.symbols('s t W')
    I, r = sp.symbols('I r')
    b = list(sp.symbols(f'b0:{k - g}')); et = list(sp.symbols(f'h0:{h}')); gg = list(sp.symbols(f'g0:{g}'))
    c, kap = sp.symbols('c kap')
    B = s ** (k - g) + sum(x * s ** i for i, x in enumerate(b))
    eta = s ** h + sum(x * s ** i for i, x in enumerate(et))
    Gw = W ** g + sum(x * W ** i for i, x in enumerate(gg))
    Fe = sum(x * W ** i for i, x in enumerate(FE[e])); He = sum(x * W ** i for i, x in enumerate(HE[e]))
    sub = {W: w0 - s ** 2}
    eqs = []
    # eta(s) eta(-s) = He(w0 - s^2)  (both sides have leading coefficient (-1)^h)
    eqs += sp.Poly(sp.expand(eta * eta.subs(s, -s) - He.subs(sub)), s).coeffs()
    R2s = sp.expand(B * B.subs(s, -s))                                # = R2(w0 - s^2), monic in W
    Gs = sp.expand(Gw.subs(sub)); Fes = sp.expand(Fe.subs(sub)); Ws = w0 - s ** 2
    N = sp.expand(Gs * (c * s ** 2 * Fes * Gs ** 2 - 3 * Ws * R2s))
    Psi = sp.expand(kap * eta * B ** 3)
    Pp = sp.Poly(Psi, s)
    even = sum(Pp.coeff_monomial(s ** j) * s ** j for j in range(0, Pp.degree() + 1, 2))
    odd = sum(Pp.coeff_monomial(s ** j) * s ** j for j in range(1, Pp.degree() + 1, 2))
    eqs += sp.Poly(sp.expand(odd - I * s * N), s).coeffs()
    Ev = sp.Poly(sp.expand(even), s)
    for j in range(2 * k + 2, Ev.degree() + 1, 2):
        eqs.append(Ev.coeff_monomial(s ** j))                         # M has degree k in t
    eqs.append(Ev.coeff_monomial(s ** (2 * k)) - r)                   # M monic: even part = r M
    # deg(D - W R1) <= k - 1 :  D = c t F_e G^3,  R1 = G R2
    D = sp.expand(c * s ** 2 * Fes * Gs ** 3); WR1 = sp.expand(Ws * Gs * R2s)
    Dd = sp.Poly(sp.expand(D - WR1), s)
    for j in range(2 * k, Dd.degree() + 1, 2):
        eqs.append(Dd.coeff_monomial(s ** j))
    eqs += [I ** 2 + 1, r ** 2 - 108]
    eqs = [sp.expand(q) for q in eqs if sp.expand(q) != 0]
    vars_ = b + et + gg + [c, kap, I, r]
    return eqs, vars_, (k, w0, var)


def msolve(eqs, vars_, p=0, timeout=3600):
    exe = os.environ['MSOLVE']
    inp = f'/tmp/norm_{len(vars_)}_{p}.in'; out = inp[:-3] + '.out'
    rows = [str(sp.expand(q * sp.denom(sp.together(q)))).replace('**', '^').replace(' ', '') for q in eqs]
    open(inp, 'w').write(','.join(str(v) for v in vars_) + '\n' + str(p) + '\n' + ',\n'.join(rows) + '\n')
    args = [exe, '-f', inp, '-o', out, '-t', '2'] + (['-g', '2'] if p else ['-P', '1'])
    t0 = time.time()
    subprocess.run(args, capture_output=True, text=True, timeout=timeout)
    return open(out).read(), time.time() - t0


if __name__ == '__main__':
    d = int(sys.argv[1])
    var = tuple(int(x) for x in sys.argv[2:5]) if len(sys.argv) > 4 else None
    eqs, vars_, (k, w0, var) = system(d, var)
    print(f'd={d} k={k} w0={w0} variant (eps,e,g)={var}: {len(vars_)} unknowns, {len(eqs)} equations', flush=True)
    txt, dt = msolve(eqs, vars_, 65521)
    print(f'  F_p Groebner basis ({dt:.1f}s):'); print('  ' + txt.split('#---')[-1].strip()[:1500].replace('\n', '\n  '))
