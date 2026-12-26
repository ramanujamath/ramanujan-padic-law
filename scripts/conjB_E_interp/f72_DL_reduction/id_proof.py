"""Round 33 for (17,6,72) (E): proof of (Id_j) of prop:Elawclosed(2), for every j (prop:Idproof in sec/digits.tex).
a_i = C(j,i)^2 C(j+i,i)^2 (Apery summand), c_i = (-1)^i C(j+i,i) C(j-1,i).
 (1) exact: sum_{i<j} c_i (g_i - g_{i+1}) = sum_{i<=j} C(j,i) C(j+i-1,i) f_i  (j<=40);
 (2) Franel: f_n = sum_k C(n,k)^2 C(2k,n), with the Zeilberger certificate printed (n<=60 checked);
 (3) termwise: sum_i C(j,i) C(j+i-1,i) C(i,k)^2 C(2k,i) = C(j,k)^2 C(j+k,k)^2 (j^2+k^2)/(j+k)^2, WZ certificate
     R = i(i-k)^2(i-m-k^2-1)/(i(m^2+2k^2m+k^2(k-1)^2) - 2km(m+k^2)), m=j(j+1), verified symbolically (and j,k<=25 numerically);
 (4) sum_i a_i [ (j^2+i^2)/(j+i)^2 - (j-i)^2(6j^2-6i-3)/j^4 ] = 0, Gosper certificate verified symbolically (and j<=30).
Usage: python3 id_proof.py"""
from fractions import Fraction as Fr
from math import comb
from sympy import symbols, cancel, together, factor, binomial, combsimp
from sympy.concrete.gosper import gosper_term
C = lambda n, k: comb(n, k) if 0 <= k <= n else 0
f = lambda n: sum(C(n, k)**3 for k in range(n + 1))
g = lambda n: (-1)**n * f(n)
ok1 = all(sum((-1)**i * C(j + i, i) * C(j - 1, i) * (g(i) - g(i + 1)) for i in range(j)) == sum(C(j, i) * C(j + i - 1, i) * f(i) for i in range(j + 1)) for j in range(1, 41))
print('(1) shift identity, j<=40:', ok1)
i, j, k, n = symbols('i j k n')
t = binomial(n, k)**2 * binomial(2 * k, n)
tau = n**2 * t - (7 * n**2 - 7 * n + 2) * t.subs(n, n - 1) - 8 * (n - 1)**2 * t.subs(n, n - 2)
Rf = gosper_term(combsimp(tau), k)
print('(2) Franel representation: certificate', factor(Rf), '; numeric n<=60:', all(f(N) == sum(C(N, K)**2 * C(2 * K, N) for K in range(N + 1)) for N in range(61)))
m = j * (j + 1)
rho = lambda ii: (j + 1) * (j + ii) / ((j + 1 - ii) * j) * (j + 1 - k)**2 * (j**2 + k**2) / ((j + k)**2 * ((j + 1)**2 + k**2))
hr = (j - i) * (j + i) * (2 * k - i) / ((i + 1 - k)**2 * (i + 1))
R = i * (i - k)**2 * (i - m - k**2 - 1) / (i * (m**2 + 2 * k**2 * m + k**2 * (k - 1)**2) - 2 * k * m * (m + k**2))
print('(3) WZ identity R(i+1)t(i+1)/t(i) - R(i) - 1 =', cancel(together(R.subs(i, i + 1) * hr * (rho(i + 1) - 1) / (rho(i) - 1) - R - 1)),
      '; numeric:', all(sum(C(J, I) * C(J + I - 1, I) * C(I, K)**2 * C(2 * K, I) for I in range(J + 1)) == Fr(C(J, K)**2 * C(J + K, K)**2 * (J * J + K * K), (J + K)**2)
                         for J in range(1, 26) for K in range(0, J + 3)))
a = binomial(j, i)**2 * binomial(j + i, i)**2
tt = a * ((j**2 + i**2) / (j + i)**2 - (j - i)**2 * (6 * j**2 - 6 * i - 3) / j**4)
Rg = gosper_term(tt, i)
print('(4) Gosper certificate', factor(Rg), '; check:', cancel(together(Rg.subs(i, i + 1) * combsimp(tt.subs(i, i + 1) / tt) - Rg - 1)),
      '; numeric j<=30:', all(sum(C(J, I)**2 * C(J + I, I)**2 * (Fr(J * J + I * I, (J + I)**2) - Fr((J - I)**2 * (6 * J * J - 6 * I - 3), J**4)) for I in range(J + 1)) == 0 for J in range(1, 31)))
