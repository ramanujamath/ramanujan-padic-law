import sympy as sp
n,k=sp.symbols('n k')
Q4=6*k**2*n**2-9*k**2*n-6*k**2-14*k*n**3-5*k*n**2+14*k*n+5*k+8*n**4+15*n**3+5*n**2-3*n-1
R=2*k**2*(3*k-2*n)*Q4/((n+1-k)**2*(n-2*k)*(n-3*k+1))
# t(n,k) = (-1)^k 3(n-2k)(2k)!(2n-2k)!(2n-3k-1)!/(k!^3 (n-k)!^3 (n-3k)!)
r1=(n+1-2*k)/(n-2*k)*(2*n-2*k+2)*(2*n-2*k+1)*(2*n-3*k+1)*(2*n-3*k)/((n+1-k)**3*(n+1-3*k))   # t(n+1,k)/t
rm=(n-1-2*k)/(n-2*k)*(n-k)**3*(n-3*k)/((2*n-2*k)*(2*n-2*k-1)*(2*n-3*k-1)*(2*n-3*k-2))       # t(n-1,k)/t
rk=-(n-2*k-2)/(n-2*k)*(2*k+2)*(2*k+1)*(n-k)**3*(n-3*k)*(n-3*k-1)*(n-3*k-2)/((k+1)**3*(2*n-2*k)*(2*n-2*k-1)*(2*n-3*k-1)*(2*n-3*k-2)*(2*n-3*k-3))  # t(n,k+1)/t
a,b,c,d=14,6,192,-12
lhs=(n+1)**3*r1-(2*n+1)*(a*n**2+a*n+b)+n*(c*n**2+d)*rm
rhs=R.subs(k,k+1)*rk-R
print('s18 certificate identity:',sp.simplify(sp.together(lhs-rhs))==0)
