"""L8 companion, archimedean side: moments of K and K', the K'-companion (proved) and the log 2 integral (reduced).

Checks for prop:L8archKp, prop:L8archmom and obs:L8archconj in sec/digits.tex.
  f(v) = (3-v)(3+v)^(-3/2),  K(v) = complete elliptic integral of modulus v,  K'(v) = K(sqrt(1-v^2)).
(1) moments mu_m = int v^m K, nu_m = int v^m K': m^2 mu_{m-1} - (m+1)^2 mu_{m+1} = -1, mu_0 = 2G, mu_1 = 1;
    (m+1)^2 nu_{m+1} = m^2 nu_{m-1} (m>=1), nu_0 = pi^2/4, nu_1 = 1.
(2) int f K' = pi/3, int f(-v) K' = 2pi/3, int f K = log 2, int f(-v) K = log(3+2 sqrt 2), and the series forms.
(3) the WZ pair (F,G) of Guillera (identity 6 of [GuilleraWZ]) as an exact rational identity (sympy),
    and L(a) = (2 sqrt3/pi)/cos(2 pi a) at sample a.
(4) the ODE in s for Gs(s) = int K(v)(1+sv)^(-1/2) dv, on Taylor coefficients.
(5) prop:L8archfrob: int f K = 4G/pi - (1/(2 sqrt3)) sum_j C(-3/2,j) Psihat((j+1)/2)/(j+1)^3.
Run: python3 scripts/conjB_L8_archimedean_moments.py  (needs mpmath, sympy)."""
from mpmath import mp, mpf, quad, sqrt, pi, agm, log, catalan, rf, binomial, nsum, inf, gamma, cos
import sympy as sp
mp.dps = 40
K = lambda v: pi/(2*agm(1, sqrt(1-v*v)))
Kp = lambda v: pi/(2*agm(1, v))
f = lambda v: (3-v)*(3+v)**mpf(-1.5)
ok = True
def chk(name, x, y, tol=mpf(10)**-30):
    global ok
    good = abs(x-y) < tol; ok &= good
    print(f'{name:58s} {"ok" if good else "FAIL"}  ({mp.nstr(x, 25)})')

# (1) moments
M = 12
mu = [2*catalan, mpf(1)]
nu = [pi**2/4, mpf(1)]
for m in range(1, M):
    mu.append((m*m*mu[m-1]+1)/mpf(m+1)**2); nu.append(m*m*nu[m-1]/mpf(m+1)**2)
for m in [0, 1, 2, 5, 8, 11]:
    chk(f'mu_{m} = int v^m K', quad(lambda v: v**m*K(v), [0, 1]), mu[m], mpf(10)**-25)
    chk(f'nu_{m} = int v^m K\'', quad(lambda v: v**m*Kp(v), [0, 1]), nu[m], mpf(10)**-25)

# (2) the four integrals
chk('int f K\' = pi/3', quad(lambda v: f(v)*Kp(v), [0, 1]), pi/3, mpf(10)**-25)
chk('int f(-v) K\' = 2pi/3', quad(lambda v: f(-v)*Kp(v), [0, 1]), 2*pi/3, mpf(10)**-25)
chk('int f K = log 2', quad(lambda v: f(v)*K(v), [0, 1]), log(2), mpf(10)**-25)
chk('int f(-v) K = log(3+2sqrt2)', quad(lambda v: f(-v)*K(v), [0, 1]), log(3+2*sqrt(2)), mpf(10)**-25)
# series forms (prop:L8archmom), 400 terms (ratio 1/9)
A = lambda n: rf(mpf(1)/4, n)*rf(mpf(1)/2, n)*rf(mpf(3)/4, n)/rf(1, n)**3
c = lambda n: rf(mpf(3)/4, n)*rf(mpf(5)/4, n)*rf(1, n)/rf(mpf(3)/2, n)**3
B = mpf(0); T = mpf(1); R = D = SE = SO = mpf(0)
for n in range(400):
    if n:
        B += mpf(16)**n/(4*n*n*binomial(2*n, n)**2); T += binomial(2*n, n)**2/mpf(16)**n
    R += (8*n+1)*A(n)/mpf(9)**n; D += (8*n+5)*c(n)/mpf(9)**n
    SE += (8*n+1)*A(n)*(2*catalan+B)/mpf(9)**n; SO += (8*n+5)*c(n)*T/mpf(9)**n
chk('Ramanujan: sum (8n+1)A_n/9^n = 2sqrt3/pi', R, 2*sqrt(3)/pi)
chk('dual: sum (8n+5)c_n/9^n = sqrt3 pi', D, sqrt(3)*pi)
E, O = SE/sqrt(3), -SO/(6*sqrt(3))
chk('E (even part) = log(2+sqrt2)', E, log(2+sqrt(2)))
chk('O (odd part)  = log(2-sqrt2)', O, log(2-sqrt(2)))

# (3) WZ pair: B(n,k) = B(n,0) (3/4)^k (1/2)_k (n+1/2)_k / ((n+1)_k (1/2-2n)_k)
n, k = sp.symbols('n k')
rn = (n+sp.Rational(1, 2))*(n+sp.Rational(1, 4))*(n+sp.Rational(3, 4))/(9*(n+1)**3)  # B(n+1,0)/B(n,0)
x = sp.Rational(1, 2)-2*n
rN = rn*(n+sp.Rational(1, 2)+k)/(n+sp.Rational(1, 2))*(n+1)/(n+1+k)*(x+k-2)*(x+k-1)/((x-2)*(x-1))  # B(n+1,k)/B(n,k)
rK = sp.Rational(3, 4)*(sp.Rational(1, 2)+k)*(n+sp.Rational(1, 2)+k)/((n+1+k)*(x+k))           # B(n,k+1)/B(n,k)
Fq = lambda nn, kk: 36*nn**2/(4*nn-2*kk-1); Gq = lambda nn, kk: 8*nn+2*kk+1
wz = sp.simplify(rN*Fq(n+1, k)-Fq(n, k)-(rK*Gq(n, k+1)-Gq(n, k)))
print(f'{"WZ identity F(n+1,k)-F(n,k) = G(n,k+1)-G(n,k) (exact)":58s} {"ok" if wz == 0 else "FAIL"}'); ok &= (wz == 0)
def Bnum(a, kk):
    b0 = mpf(9)**-a*gamma(a+0.5)*gamma(a+0.25)*gamma(a+0.75)/(gamma(a+1)**3*gamma(0.5)*gamma(0.25)*gamma(0.75))
    return b0*(mpf(3)/4)**kk*rf(0.5, kk)*rf(a+0.5, kk)/(rf(a+1, kk)*rf(0.5-2*a, kk))
for a in [mpf(0), mpf('0.1'), mpf('0.5'), mpf('0.9')]:
    La = nsum(lambda m: Bnum(a+m, 0)*(8*(a+m)+1), [0, inf]) - nsum(lambda kk: Bnum(a, kk)*36*a*a/(4*a-2*kk-1), [0, inf])
    chk(f'L({a}) = (2sqrt3/pi)/cos(2 pi a)', La, 2*sqrt(3)/pi/cos(2*pi*a))

# (4) ODE: [th^3 - s^2(th+1/2)(th+1)(th+3/2)] Gs = -(1/2) s (1+s)^(-3/2),  Gs = sum binom(-1/2,m) mu_m s^m
g = [binomial(-0.5, m)*mu[m] for m in range(M)]
for m in range(2, M):
    lhs = m**3*g[m]-(m-mpf(3)/2)*(m-1)*(m-mpf(1)/2)*g[m-2]
    chk(f'ODE coefficient of s^{m}', lhs, -binomial(-1.5, m-1)/2)
# (5) prop:L8archfrob: Frobenius decomposition through Guillera's shifted sums Psi(x)
Ax = lambda x: gamma(x+0.25)*gamma(x+0.5)*gamma(x+0.75)/(gamma(x+1)**3*gamma(0.25)*gamma(0.5)*gamma(0.75))
Psih = lambda x: nsum(lambda m: rf(x+0.25, m)*rf(x+0.5, m)*rf(x+0.75, m)/rf(x+1, m)**3*(8*(m+x)+1)*mpf(9)**(-m-x), [0, inf])
SF = nsum(lambda j: binomial(-1.5, j)*Psih((j+1)/2)/(j+1)**3, [0, inf])
chk('prop:L8archfrob: int f K via Psi(x), x in Z/2', 4*catalan/pi-SF/(2*sqrt(3)), log(2))
chk('prop:L8archfrob: int f K\' via Psi(1/2)', pi/2-Psih(mpf(1)/2)/(2*sqrt(3)), pi/3)
print('ALL OK' if ok else 'SOME CHECK FAILED')
