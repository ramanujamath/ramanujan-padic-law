"""Level-1 family (1/2)(1/6)(5/6): the character chi and the constant c of the mod p^4 law.

SUPERSEDED for c (Dec 2026): the exact closed form X = R(E6/E4^{1/2}) is checked in level1_closed_form.py.
The leading-term formula below is kept for the record.

1. chi.  Exact rule, checked for all 11 series in data/law_table_level1.csv:
       chi_D = chi_{d_K} * chi_{Q(sqrt(1-z))},   z = 1728/j(tau0),   1 - z = E6(tau0)^2 / E4(tau0)^3.
   The same rule reproduces the level-4 1103 series (D = -8 = disc(-232*29)) and the level-2 series
   (42n+5)/64^n (D = -4 = disc(-7*7)) of data/law_table.csv.

2. c.  Conjectural leading form (the l -> 1 limit of  kappa_l * (G(l tau) - G(tau)),  kappa_l = gamma_s*240/(l^2-1)):
       c ~ -(25/3) * z * A * X(tau0) / ( sqrt(1-z) * L(2, chi_D) ),
       X(tau0) = y dG/dy (tau0) - zeta(3) / (120 pi y0),        25/3 = 120 * gamma_6,  gamma_6 = (1/2)(1/6)(5/6),
   with G(tau) = (Im tau)^2/(4 pi^2) sum' |m + n tau|^{-4}, and A the slope of the series.
   The correction -zeta(3)/(120 pi y) = -zeta(-3) zeta(3)/(pi y) was found numerically.
   This is NOT an exact formula: the relative error falls from 7e-3 at d = 7 to 8e-11 at d = 67 and 3e-17 at d = 163,
   i.e. an exponentially small (in y0) correction of Fourier shape sigma_{-3}(n) P(n y) q^n is still missing.

Prints, for each series: the fitted c, the prediction, and the relative error; and checks the chi rule.
Requires mpmath and sympy.
"""
import csv, os, mpmath as mp, sympy as sp
from fractions import Fraction as Fr

mp.mp.dps = 40
here = os.path.dirname(os.path.abspath(__file__))


def fund(m):
    s = 1
    for q, e in sp.factorint(m).items():
        if q == -1:
            s = -s
        elif e % 2:
            s *= q
    return s if s % 4 == 1 else 4 * s


def G(x, y):
    """y^2/(4 pi^2) sum' |m tau + n|^{-4} via its Fourier expansion (s = 2)."""
    tot = 2 * mp.zeta(4) * y ** 2 + mp.pi * mp.zeta(3) / y
    acc = 0
    for n in range(1, 400):
        sig = sum(mp.mpf(dd) ** -3 for dd in range(1, n + 1) if n % dd == 0)
        t = mp.mpf(n) ** 1.5 * sig * mp.besselk(1.5, 2 * mp.pi * n * y) * mp.cos(2 * mp.pi * n * x)
        acc += t
        if abs(t) < mp.mpf(10) ** -45:
            break
    return (tot + 8 * mp.pi ** 2 * mp.sqrt(y) * acc) / (4 * mp.pi ** 2)


def L2(D):
    f = abs(D)
    return sum(mp.mpf(int(sp.kronecker_symbol(D, a))) * mp.zeta(2, mp.mpf(a) / f) for a in range(1, f + 1)) / f ** 2


for r in csv.DictReader(open(os.path.join(here, '..', 'data', 'law_table_level1.csv'))):
    d, j, D, c = int(r['d']), int(r['j']), int(r['chi=psi (disc)']), Fr(r['c'])
    A, B = map(int, r['polynomial'].replace('n', '').split('+'))
    zf = Fr(1728, j)
    rule = fund(fund(-d) * fund((1 - zf).numerator * (1 - zf).denominator))
    x0 = mp.mpf(0) if d % 4 == 0 else mp.mpf(1) / 2
    y0 = mp.sqrt(d) / 2
    X = mp.diff(lambda l: G(l * x0, l * y0), 1) - mp.zeta(3) / (120 * mp.pi * y0)
    z = mp.mpf(zf.numerator) / zf.denominator
    pred = -(mp.mpf(25) / 3) * z * A * X / (mp.sqrt(1 - z) * L2(D))
    cf = mp.mpf(c.numerator) / c.denominator
    print(f"{r['label']:7s} chi rule {'OK ' if rule == D else 'BAD'} (D={D})  c={str(c):>9s}  "
          f"pred={mp.nstr(pred, 14):>20s}  rel.err={mp.nstr(abs(pred / cf - 1), 3)}")
