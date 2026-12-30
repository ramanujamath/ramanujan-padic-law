from sympy import *
from sympy.concrete.gosper import gosper_normal
from sympy.solvers.solvers import solve as ssolve
def gosper_ratio(r, n):
    """r: rational function of n = t(n+1)/t(n). Return y(n) rational with y(n+1) r - y(n) = 1, or None."""
    p, q = fraction(factor(r))
    A, B, C = gosper_normal(p, q, n)   # r = A/B * C(n+1)/C(n)
    a, b, c = Poly(A, n), Poly(B.subs(n, n-1), n), Poly(C, n)
    # solve a x(n+1) - b x(n) = c   (Gosper: A x(n+1) - B(n-1) x(n) = C(n))
    da, db, dc = a.degree(), b.degree(), c.degree()
    lc = (a - b)
    if lc.is_zero: D = dc - da + 1
    else:
        d1 = lc.degree()
        D = dc - max(da, db)
        if (a.degree()==b.degree()) and (a - b).degree() == da - 1:
            # special case
            Dcand = expand((b.coeff_monomial(n**(da-1)) - a.coeff_monomial(n**(da-1)))/a.LC())
            if Dcand.is_Integer: D = max(D, int(Dcand))
        D = max(D, dc - max(da,db)+1)
    if D < 0: return None
    xs = symbols('x0:%d' % (D+1))
    X = sum(xs[i]*n**i for i in range(D+1))
    eq = expand(A*X.subs(n, n+1) - B.subs(n, n-1)*X - C)
    coeffs = Poly(eq, n).all_coeffs()
    sol = ssolve(coeffs, xs, dict=True)
    if not sol: return None
    X = X.subs(sol[0]).subs({x:0 for x in xs})
    return factor(B.subs(n, n-1)*X/C)
