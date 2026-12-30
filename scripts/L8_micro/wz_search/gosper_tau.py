# The term tau(n) = (16n-1)/n^2 * 9^n (1/4)_n n!^2/((1/8)_n (5/8)_n (3/4)_n)  (X_p/p in hypergeometric form, m -> -1/4)
# is not Gosper-summable over Q; nor are the variants with linear factor 16n+1, 8n+1 or without 1/n^2.
from sympy import symbols, Rational as R, factor
from gos import gosper_ratio
n = symbols('n')
r = 9*(16*n+15)*n**2*(n+R(1,4))/((16*n-1)*(n+R(1,8))*(n+R(5,8))*(n+R(3,4)))
print('tau:', gosper_ratio(factor(r), n))
for a, b in [(16, -1), (8, 1), (16, 1)]:
    r2 = 9*(a*(n+1)+b)/(a*n+b)*(n+R(1,4))*(n+1)**2/((n+R(1,8))*(n+R(5,8))*(n+R(3,4)))
    print((a, b), gosper_ratio(factor(r2), n))
