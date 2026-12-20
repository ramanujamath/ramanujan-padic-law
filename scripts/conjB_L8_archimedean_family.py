"""L8 archimedean companion: the same log evaluations at Ramanujan's other signature-4 CM points (obs:L8archfamily),
and the Gamma0(2)+ higher Green function at (i sqrt(3/2), i/sqrt2) (rem:L8archGZ).

(1) For Ramanujan's series sum (a+bn) A_n z^n = c/pi, A_n = (1/4)_n(1/2)_n(3/4)_n/n!^3, at z = s^2 (CM point i sqrt(N/2)
    of X_0(2), checked through F(1-x)/F(x) = sqrt N with z = 4x(1-x)), and sign e = +-1:
      Y_e = (1/c) int_0^1 (a + (a - b/4) e s v)(1 + e s v)^(-3/2) K(v) dv.
    Prints Y_e and the closed forms found by PSLQ (checked here to 60 digits).
(2) --green: S(T) = sum over gamma in Gamma0(2)/+-1 with cosh d <= T of Q_1(cosh d(tau0, gamma tau_e)); the Gamma0(2)+ Green
    function is G_2 = -4 S(infinity). Slow (minutes).
Run: python3 scripts/conjB_L8_archimedean_family.py [--green]"""
import sys, math
from mpmath import mp, mpf, sqrt, pi, log, agm, quad, hyp2f1, nint, rf
mp.dps = 60
K = lambda v: pi/(2*agm(1, sqrt(1-v*v)))
A = lambda n: rf(mpf(1)/4, n)*rf(mpf(1)/2, n)*rf(mpf(3)/4, n)/rf(1, n)**3
CASES = [  # N, a, b, z, sign, closed form for Y (None = not found)
    (3, 1, 8, mpf(1)/9, +1, log(2)/2), (3, 1, 8, mpf(1)/9, -1, log(1+sqrt(2))),
    (5, 1, 10, mpf(1)/81, +1, log((1+sqrt(5))/2)), (5, 1, 10, mpf(1)/81, -1, log(2)),
    (9, 3, 40, mpf(1)/49**2, +1, None), (9, 3, 40, mpf(1)/49**2, -1, mpf(3)/2*log(mpf(3)/2)),
    (11, 19, 280, mpf(1)/99**2, +1, log(5)-mpf(3)/2*log(2)), (11, 19, 280, mpf(1)/99**2, -1, None),
    (29, 1103, 26390, mpf(1)/99**4, +1, None), (29, 1103, 26390, mpf(1)/99**4, -1, log(mpf(224)/125))]
ok = True
for N, a, b, z, e, cf in CASES:
    s = sqrt(z); x = (1-sqrt(1-z))/2
    NN = nint((hyp2f1(0.25, 0.75, 1, 1-x)/hyp2f1(0.25, 0.75, 1, x))**2)
    c = pi*sum((a+b*n)*A(n)*z**n for n in range(int(200/abs(log(z)))+10))
    Y = quad(lambda v: (a+(a-mpf(b)/4)*e*s*v)*(1+e*s*v)**mpf(-1.5)*K(v), [0, 1])/c
    line = f'N={N:2d} (check {int(NN)}) z={mp.nstr(z, 6):>12} e={e:+d}  c^2={mp.nstr(c*c, 12):>14}  Y={mp.nstr(Y, 30)}'
    if cf is not None:
        good = abs(Y-cf) < mpf(10)**-50; ok &= good
        line += f'  closed form {"ok" if good else "FAIL"}'
    else:
        line += '  (no closed form found)'
    print(line)
print('ALL OK' if ok else 'SOME CHECK FAILED')
if '--green' in sys.argv:
    import numpy as np
    t0 = 1j*math.sqrt(1.5); te = 1j/math.sqrt(2)
    Q1 = lambda t: 0.5*t*np.log((t+1)/(t-1))-1
    def S(T):
        y0 = t0.imag; tot = 0.0
        def orbit(w):
            yw, xw = w.imag, w.real
            val = (T-1)*2*y0*yw-(y0-yw)**2
            if val < 0: return 0.0
            R = math.sqrt(val); n = np.arange(math.floor(-xw-R), math.ceil(-xw+R)+1)
            ch = 1+((xw+n)**2+(y0-yw)**2)/(2*y0*yw); ch = ch[(ch <= T) & (ch > 1+1e-12)]
            return Q1(ch).sum()
        tot += orbit(te); cc = 2; ye = te.imag
        while y0*cc*cc*ye/2 <= 2*T:
            dmax = int(math.sqrt(4*T*ye/y0)+2)
            for d in range(-dmax, dmax+1):
                if math.gcd(cc, d) == 1:
                    tot += orbit(pow(d, -1, cc)/cc-1/(cc*(cc*te+d)))
            cc += 2
        return tot
    r = [S(T) for T in (2000, 8000, 32000)]
    R1, R2 = (4*r[1]-r[0])/3, (4*r[2]-r[1])/3
    print('S(T) =', r, ' extrapolated S =', (16*R2-R1)/15, ' G_2 = -4S')
