"""Archimedean twins of D(u), D(s~): I_y = int_0^1 sum_M (BM+B-A) y_M (x t(1-t))^M dt, x = 1/(cz), z<0,
computed from the ODE L_2 y = rhs (rhs = 0 for u, Y/2 for the companion s~), continued along Y<0."""
import mpmath as mp
from fractions import Fraction as Fr

def series(abc, N, comp):
    a, b, c = abc
    y = [mp.mpf(0) if comp else mp.mpf(1), mp.mpf(1)/2 if comp else mp.mpf(b)]
    for n in range(2, N):
        y.append(((a*n*n - a*n + b)*y[n-1] - c*(n-1)**2*y[n-2])/mp.mpf(n*n))
    return y

def make_solution(abc, comp, Yend, Y0=mp.mpf(-1)/50, N=400):
    a, b, c = abc
    co = series(abc, N, comp)
    y0 = mp.fsum(cf*Y0**n for n, cf in enumerate(co))
    d0 = mp.fsum(n*cf*Y0**(n-1) for n, cf in enumerate(co) if n)
    def F(Y, v):
        yv, dv = v
        th1 = Y*dv
        rhs = Y/2 if comp else 0
        # (1-aY+cY^2) th2 = rhs + (aY-2cY^2) th1 + (bY-cY^2) y ; th2 = Y^2 y'' + Y y'
        th2 = (rhs + (a*Y - 2*c*Y**2)*th1 + (b*Y - c*Y**2)*yv)/(1 - a*Y + c*Y**2)
        ypp = (th2 - th1)/Y**2
        return [dv, ypp]
    # integrate in r = -Y (odefun goes forward only): d/dr = -d/dY
    G = lambda r, v: (lambda w: [-w[0], -w[1]])(F(-r, v))
    sol = mp.odefun(G, -Y0, [y0, d0])
    def val(Y):
        if Y > Y0:  # near 0 use the series
            return (mp.fsum(cf*Y**n for n, cf in enumerate(co)), mp.fsum(n*cf*Y**(n-1) for n, cf in enumerate(co) if n))
        r = sol(-Y); return (r[0], r[1])
    return val

def twin(abc, z, A, B, comp):
    a, b, c = abc
    x = 1/(mp.mpf(c)*mp.mpf(z.numerator)/z.denominator)
    val = make_solution(abc, comp, x/4)
    f = lambda s: (lambda v: B*x*s*v[1] + (B-A)*v[0])(val(x*s))
    return 2*mp.quad(lambda s: f(s)/mp.sqrt(1-4*s), [0, mp.mpf(1)/8, mp.mpf(1)/4])

if __name__ == '__main__':
    import sys
    mp.mp.dps = int(sys.argv[1]) if len(sys.argv) > 1 else 25
    cl = mp.nsum(lambda n: 1/(3*n+1)**2 - 1/(3*n+2)**2, [0, mp.inf])
    for name, abc, z, A, B in [('L9 -1/54', (9, 3, 27), Fr(-1, 54), 2, 7), ('L9 -1/243', (9, 3, 27), Fr(-1, 243), 26, 133),
                               ('1039 -1/12', (10, 3, 9), Fr(-1, 12), 3, 8), ('1039 -1/108', (10, 3, 9), Fr(-1, 108), 13, 56),
                               ('1039 -1/2700', (10, 3, 9), Fr(-1, 2700), 253, 1976), ('1039 -1/24300', (10, 3, 9), Fr(-1, 24300), 2239, 22568)]:
        Iu = twin(abc, z, A, B, False); Is = twin(abc, z, A, B, True)
        print(name, 'I_u =', mp.nstr(Iu, mp.mp.dps-3), ' I_s =', mp.nstr(Is, mp.mp.dps-3), ' I_s/L(chi_-3,2) =', mp.nstr(Is/cl, mp.mp.dps-5), '  identify:', mp.identify(Iu), mp.identify(Is/cl), flush=True)
