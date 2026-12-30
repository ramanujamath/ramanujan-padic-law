# The kernel of G0 factorizes, a_k f_j [j<=k]; so after either order of summation the inner sum is a
# partial sum of a single-index hypergeometric term.  Gosper's algorithm decides whether it has a closed form.
from sympy import symbols, rf, factorial, binomial, Rational as R, simplify
from sympy.concrete.gosper import gosper_sum
k, j, m, h, N, x = symbols('k j m h N x', integer=True)
a_k = (18+162*k)*R(-1, 80)**k*rf(R(1, 2), k)*rf(R(1, 3), k)*rf(R(2, 3), k)/factorial(k)**3
f_j = factorial(j-1)**2/(rf(R(1, 3), j)*rf(R(2, 3), j))
print('a_k Gosper-summable:', gosper_sum(a_k, (k, 0, m)))
print('f_j Gosper-summable:', gosper_sum(f_j, (j, 1, m)))
# Apery form modulo p (k <= N): a_k == (18+162k) x^k C(h,k)C(N,k)C(N+k,k), f_j == (-1)^j/(j^2 C(N,j)C(N+j,j));
# with h, N, x symbolic (Gosper over Q(h,N,x)), and at the numerical x of 1/8748
b_k = (18+162*k)*x**k*binomial(h, k)*binomial(N, k)*binomial(N+k, k)
print('Apery-form a_k (symbolic x):', gosper_sum(b_k, (k, 0, m)))
print('Apery-form a_k (x=1/80):', gosper_sum(b_k.subs(x, R(1, 80)), (k, 0, m)))
print('Apery-form a_k (x=-1/80):', gosper_sum(b_k.subs(x, R(-1, 80)), (k, 0, m)))
fa = (-1)**j/(j**2*binomial(N, j)*binomial(N+j, j))
print('Apery-form f_j:', gosper_sum(fa, (j, 1, m)))
