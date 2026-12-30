# Apery's n-telescoping for zeta(2): c_{n,k} = 2 sum_{m<=n}(-1)^(m-1)/m^2 + sum_{m<=k}(-1)^(n+m-1)/(m^2 C(n,m)C(n+m,m))
# satisfies c_{n,k}-c_{n-1,k} = 2(-1)^(n+k-1) k!^2 (n-k-1)!/(n (n+k)!); this turns the inner sums of the
# Apery form of G0 (mod p) into a two-index kernel; test whether its inner sum over k has a closed form.
from sympy import symbols, factorial, binomial, Rational as R, simplify, harmonic
from sympy.concrete.gosper import gosper_sum
k, h, N, nu, x, m = symbols('k h N nu x m', integer=True)
# check the telescoping identity for s_n(k)=sum_{i<=k}(-1)^(i-1)/(i^2 C(n,i)C(n+i,i)), c=H2_n+s/2
from fractions import Fraction as Fr
from math import comb, factorial as fa
def c(n, kk): return 2*sum(Fr((-1)**(i-1), i*i) for i in range(1, n+1))+sum(Fr((-1)**(n+i-1), i*i*comb(n, i)*comb(n+i, i)) for i in range(1, kk+1))
ok = all(c(n, kk)-c(n-1, kk) == Fr(2*(-1)**(n+kk-1)*fa(kk)**2*fa(n-kk-1), n*fa(n+kk)) for n in range(2, 14) for kk in range(1, n))
print('Apery telescoping identity (2<=n<14, k<n):', ok)
K2 = (18+162*k)*x**k*binomial(h, k)*factorial(N+k)*factorial(nu-k-1)/(factorial(N-k)*factorial(nu+k))
print('two-index kernel, Gosper in k (symbolic h,N,nu,x):', gosper_sum(K2, (k, 0, m)))
print('two-index kernel, Gosper in k (x=-1/80):', gosper_sum(K2.subs(x, R(-1, 80)), (k, 0, m)))
