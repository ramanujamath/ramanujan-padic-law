"""Primes excluded by the hypotheses of Theorem FrobC(3) for the three rational L9 series,
beyond those already excluded in Theorem T1fourall (6AB, num/den of z and P(z)).

Good family (9,3,-27,0), Q(w) = 1-18w-27w^2, x = -w/Q(w) (s = -1).
A + B theta_x = sqrt(Q) (A' + B' theta_w) sqrt(Q)^{-1}, so B' = B h, A' = A + B' l,
with h = Q/(Q - wQ'), l = wQ'/(2Q).
Conditions (Theorem G2all other than (I1), plus FrobC(3)): p >= 7, p not dividing 6c den(z),
disc K, disc k = Q(w0); w0, P(w0) (= Q(w0) here), A'(w0), B'(w0), Q(w0), 1 - c w0^2, a(z) = P(z) units.
Units in k (x) Z_p are tested through norms (resultants with the minimal polynomial of w0).
Run: python3 -I scripts/T1_inert_four/l9_frobc_primes.py
"""
from sympy import symbols, Rational, Poly, resultant, factorint, together, fraction, numer, diff

w = symbols('w')
Q = 1 - 18*w - 27*w**2
c = -27
h = Q/(Q - w*diff(Q, w))
l = w*diff(Q, w)/(2*Q)
series = [(Rational(1, 640332), 58831, 786638, -163),
          (Rational(-1, 54), 2, 7, -4),
          (Rational(-1, 243), 26, 133, -7)]


def primes_of(r):
    r = Rational(r)
    out = set()
    for x in (r.p, r.q):
        if abs(x) > 1:
            out |= set(factorint(abs(x)))
    return out


for z, A, B, DK in series:
    K = numer(together(-w/Q - z))

    def norm_primes(e):
        n, d = fraction(together(e))
        return primes_of(Rational(resultant(Poly(n, w), Poly(K, w))) / Rational(resultant(Poly(d, w), Poly(K, w))))

    Pz = 1 - 36*z + 432*z**2
    base = primes_of(6*A*B) | primes_of(z) | primes_of(Pz)
    cond = {"w0": norm_primes(w), "Q(w0)": norm_primes(Q), "1-cw0^2": norm_primes(1 - c*w**2),
            "A'(w0)": norm_primes(A + B*h*l), "B'(w0)": norm_primes(B*h),
            "disc(min poly of w0)": primes_of(Poly(K, w).discriminant()),
            "disc K": primes_of(DK), "6c den z": primes_of(6*c*z.q)}
    new = sorted(q for q in set().union(*cond.values()) - base if q >= 7)
    print(f"L9 z={z}: min poly of w0 = {Poly(K, w).as_expr()}")
    for k, v in cond.items():
        print(f"   {k}: {sorted(v)}")
    print(f"   excluded by FrobC(3) beyond T1fourall's primes (p>=7): {new}")
