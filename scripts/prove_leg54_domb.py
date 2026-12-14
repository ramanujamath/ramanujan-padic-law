"""Exact proof of the cubic relation between Leg(54,21,729) and Domb (and the analogous Moebius relations of
Leg54 and Leg32 to the hypergeometric families d = 3, 2).

Claim 1 (Leg54 <- Domb):  F_C(x(w)) = (1+2w) sqrt((1-16w)/(1-4w)) F_Domb(w),   x(w) = -w^2/((1+2w)^2 (1-16w)),
  F_C(x) = sum C(2n,n) u_n x^n, u = Zagier (54,21,729);  F_Domb(w) = sum d_n w^n,  d_n = sum C(n,k)^2 C(2k,k) C(2n-2k,n-k).
Claim 2 (Leg54 <- 3F2(1/3,1/2,2/3)):  F_C(x) = (1-108x)^(-1/2) G_3(-x/(1-108x)),  G_3(Z) = sum C(2n,n)(3n)!/n!^3 Z^n.
Claim 3 (Leg32 <- 3F2(1/2,1/2,1/2)):  F_C(x) = (1-64x)^(-1/2) G_2(-x/(1-64x)),  G_2(Z) = sum C(2n,n)^3 Z^n, u = (32,12,256).

Method (as scripts/prove_pullbacks.py): work in the differential field Q(w)(S, y0, y1, y2), S^2 = R(w), y0'=y1, y1'=y2,
y2' from the source operator L_src (Domb, or the hypergeometric operator in Z).  Write the C-family operator L3 in w
through theta_x = (x/x'(w)) d/dw and check that L3(S*y0) = 0 identically.  Then S * ker(L_src) lies in ker(L3 o x).
In Claim 1, x = -w^2 + O(w^3), so L3 pulled back by x has indicial polynomial (theta_w/2)^3 at w = 0: its solutions
holomorphic at 0 form a line.  Both sides are holomorphic at 0 with constant term 1, so they agree.  In Claims 2, 3 the
map is a Moebius map with x = -Z + O(Z^2) and the same argument applies.
The script also checks the identities on the first 40 coefficients (independent of the differential computation)
and runs a negative control."""
import sympy as sp
from fractions import Fraction as Fr
from math import comb, factorial

w, S, y0, y1, y2 = sp.symbols('w S y0 y1 y2')

def thetapoly_op(coeff_list):
    """operator sum_j P_j(w) theta^j given as dict j -> P_j; returns (c3,c2,c1,c0) in d/dw form."""
    D = sp.symbols('D0:4')
    th = {0: D[0], 1: w*D[1], 2: w**2*D[2] + w*D[1], 3: w**3*D[3] + 3*w**2*D[2] + w*D[1]}
    L = sp.expand(sum(P*th[j] for j, P in coeff_list.items()))
    return [L.coeff(D[i]) for i in range(4)]

def check(abc, src, x, R):
    """abc: Zagier triple of the C-family; src: theta-polynomial dict of the source operator in w; x = x(w); S^2 = R."""
    a, b, c = abc
    c0, c1, c2, c3 = thetapoly_op(src)
    y3 = sp.together(-(c2*y2 + c1*y1 + c0*y0)/c3)
    dR = sp.diff(R, w)
    def d(e):
        return (sp.diff(e, w) + sp.diff(e, S)*dR/(2*S) + sp.diff(e, y0)*y1 + sp.diff(e, y1)*y2 + sp.diff(e, y2)*y3)
    xp = sp.diff(x, w)
    thx = lambda e: sp.together(x/xp*d(e))
    f0 = S*y0; f1 = thx(f0); f2 = thx(f1); f3 = thx(f2)
    L3 = (f3 - 2*x*(2*a*f3 + 3*a*f2 + (a + 2*b)*f1 + b*f0) + 4*c*x**2*(4*f3 + 12*f2 + 11*f1 + 3*f0))
    num = sp.Poly(sp.expand(sp.numer(sp.together(L3))), S)
    red = 0
    for (k,), cf in zip(num.monoms(), num.coeffs()):
        red += cf*R**(k//2)*S**(k % 2)
    red = sp.numer(sp.together(red))
    return sp.expand(red) == 0

# theta-form of the operators
th = sp.symbols('th')
def op(expr_in_th):
    P = sp.Poly(sp.expand(expr_in_th), th)
    return {k[0]: cf for k, cf in zip(P.monoms(), P.coeffs())}
# Domb (A,B,C,D) = (10,4,64,0): theta^3 - w(2th+1)(10th^2+10th+4) + 64 w^2 (th+1)^3
DOMB = op(th**3 - w*(2*th + 1)*(10*th**2 + 10*th + 4) + 64*w**2*(th + 1)**3)
# hypergeometric G_3(Z) = sum C(2n,n)(3n)!/n!^3 Z^n: theta^3 - 108 Z (th+1/2)(th+1/3)(th+2/3)  (variable named w)
HYP3 = op(th**3 - 108*w*(th + sp.Rational(1, 2))*(th + sp.Rational(1, 3))*(th + sp.Rational(2, 3)))
HYP2 = op(th**3 - 64*w*(th + sp.Rational(1, 2))**3)

def series_check(N=40):
    def zag(a, b, c):
        u = [Fr(1), Fr(b)]
        for n in range(1, N):
            u.append(Fr((a*n*n + a*n + b)*u[n] - c*n*n*u[n - 1], (n + 1)**2))
        return u
    W = sp.symbols('W')
    out = []
    # Claim 1
    u = zag(54, 21, 729)
    FC = sum(comb(2*n, n)*u[n]*sp.Symbol('X')**n for n in range(N))
    d = [sum(comb(n, k)**2*comb(2*k, k)*comb(2*n - 2*k, n - k) for k in range(n + 1)) for n in range(N)]
    X = -W**2/((1 + 2*W)**2*(1 - 16*W))
    lhs = sp.series(FC.subs(sp.Symbol('X'), X), W, 0, N).removeO()
    rhs = sp.series((1 + 2*W)*sp.sqrt((1 - 16*W)/(1 - 4*W))*sum(d[n]*W**n for n in range(N)), W, 0, N).removeO()
    out.append(sp.expand(lhs - rhs) == 0)
    return out

if __name__ == '__main__':
    print('Claim 1  Leg54 <- Domb, cubic map :', check((54, 21, 729), DOMB, -w**2/((1 + 2*w)**2*(1 - 16*w)),
                                                         (1 + 2*w)**2*(1 - 16*w)/(1 - 4*w)), flush=True)
    # Claims 2, 3: source variable Z = w, x = -w/(1-108w), 1-108x = 1/(1-108 w), so S = (1-108x)^(-1/2) = sqrt(1-108w)
    print('Claim 2  Leg54 <- 3F2(1/3,1/2,2/3):', check((54, 21, 729), HYP3, -w/(1 - 108*w), 1 - 108*w), flush=True)
    print('Claim 3  Leg32 <- 3F2(1/2,1/2,1/2):', check((32, 12, 256), HYP2, -w/(1 - 64*w), 1 - 64*w), flush=True)
    print('control (wrong multiplier)       :', check((54, 21, 729), DOMB, -w**2/((1 + 2*w)**2*(1 - 16*w)),
                                                       (1 + 2*w)**2*(1 - 16*w)/(1 + 4*w)), flush=True)
    print('series check of Claim 1 to w^40  :', series_check(), flush=True)
