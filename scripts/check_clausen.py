"""Check  sum_n C(2n,n) u_n x^n = (1 - c t^2) f(t)^2,  x = t(1 - a t + c t^2)/(1 - c t^2)^2,  f = sum u_n t^n,
for the eight C-families of scripts/anomalous_catalogue.py, to N terms."""
import sys, os, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from anomalous_catalogue import zagier, FAMILIES
N = int(sys.argv[1]) if len(sys.argv) > 1 else 24
t = sp.symbols('t')
for name, (kind, abc) in FAMILIES.items():
    if kind != 'cb': continue
    a, b, c = abc; u = zagier(a, b, c, N + 2)
    f = sum(u[n] * t ** n for n in range(N))
    x = sp.series(t * (1 - a * t + c * t ** 2) / (1 - c * t ** 2) ** 2, t, 0, N).removeO()
    F = 0; xp = sp.Integer(1)
    for n in range(N):
        F += math.comb(2 * n, n) * u[n] * xp
        xp = sp.expand(xp * x); xp = sum(xp.coeff(t, k) * t ** k for k in range(N))
    diff = sp.expand(F - (1 - c * t ** 2) * f ** 2)
    ok = all(diff.coeff(t, k) == 0 for k in range(N))
    print(f'{name:18s} identity to O(t^{N}):', ok)
