"""Archimedean analogue of D: I_y = int_0^1 sum_M (BM+B-A) y_M (x t(1-t))^M dt (analytically continued)."""
import mpmath as mp
mp.mp.dps = 40
def kap(J):
    k = [mp.mpf(0)]*J
    for j in range(1, J):
        prev = k[j-3] if j >= 3 else 0
        k[j] = ((-3)**(j-1) - 27*(j-1)*(j-2)*prev)/mp.mpf(j*j)
    return k
def hcoef(J):
    h = [mp.mpf(0)]*J
    for j in range(0, J, 3):
        m = j//3
        h[j] = (-1)**m*mp.factorial(3*m)/mp.factorial(m)**3
    return h
J = 600
K = kap(J); H = hcoef(J)
def gen(coef, Y):
    tau = Y/(1-3*Y)
    return mp.fsum(c*tau**j for j, c in enumerate(coef))/(1-3*Y)
def integrand(coef, scale, x, A, B, t):
    Y = x*t*(1-t)
    G = lambda y: scale*gen(coef, y)
    d = mp.diff(G, Y)
    return B*Y*d + (B-A)*G(Y)
for (x, A, B, name) in [(-2, 2, 7, '-1/54'), (-9, 26, 133, '-1/243')]:
    Iu = mp.quad(lambda t: integrand(H, 1, x, A, B, t), [0, 0.5, 1])
    Is = mp.quad(lambda t: integrand(K, mp.mpf(1)/2, x, A, B, t), [0, 0.5, 1])
    print(name, 'I_u', Iu, ' I_s', Is)
    cl = mp.nsum(lambda n: 1/(3*n+1)**2 - 1/(3*n+2)**2, [0, mp.inf])  # L(chi_-3,2)
    for v, nm in [(Iu, 'Iu'), (Is, 'Is')]:
        print(nm, mp.identify(v), mp.pslq([v, 1, mp.log(2), mp.log(3), mp.pi/mp.sqrt(3), mp.pi*mp.sqrt(3)*mp.log(2), mp.pi*mp.sqrt(3)*mp.log(3), mp.pi**2, cl, mp.sqrt(3)*cl], maxcoeff=10**5, maxsteps=10**6))
