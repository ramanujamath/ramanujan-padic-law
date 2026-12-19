"""prop:L8second in sec/digits.tex (2026-12-19): closed form of the companion s_n of L8 (C-family (12,4,32)).
  v_n = sum_k t(n,k),  t(n,k) = C(2n,n)C(n,k)C(2k,k)C(2n-2k,n-k)
  4 s_n = sum_k t(n,k) (E_k + F_k (H_k - H_{n-k} + O_{n-k} - O_k)),  E_k, F_k partial sums of sum (-1)^m/(2m+1)^{2,1}, O_k = sum_{l<=k} 1/(2l-1)
  4G v_n - 16 s_n = c_n sum_{t>=0} (-1)^t R_n(t),  c_n = 4^n (2n)!/n!,  R_n(t) = (t+1)_n / (t+1/2)_{n+1}^2.
Checks: (1) closed forms exactly for n<40; (2) both telescoping certificates as rational-function identities (sympy);
(3) the linear form numerically for n<=6.  Usage: python3 conjB_L8_second_solution.py"""
from fractions import Fraction as Fr
from math import factorial as f
import sympy as sp, mpmath as mp
a,b,c=12,4,32
def seq(y0,y1,N):
    y=[Fr(y0),Fr(y1)]
    for n in range(2,N):
        P=2*(2*n-1)*(a*(n-1)**2+a*(n-1)+b); Q=4*c*(n-1)*(2*n-3)*(2*n-1)
        y.append((P*y[n-1]-Q*y[n-2])/n**3)
    return y
N=40; v=seq(1,8,N); s=seq(0,1,N)
E=[Fr(0)];F=[Fr(0)];O=[Fr(0)];H=[Fr(0)]
for m in range(N+1):
    E.append(E[-1]+Fr((-1)**m,(2*m+1)**2)); F.append(F[-1]+Fr((-1)**m,2*m+1)); O.append(O[-1]+Fr(1,2*m+1)); H.append(H[-1]+Fr(1,m+1))
t=lambda n,k: Fr(f(2*n)*f(2*k)*f(2*n-2*k), f(n)*f(k)**3*f(n-k)**3)
print('(1) v_n closed form, n<40:', all(sum(t(n,k) for k in range(n+1))==v[n] for n in range(N)))
print('(1) s_n closed form, n<40:', all(4*s[n]==sum(t(n,k)*(E[k]+F[k]*(H[k]-H[n-k]+O[n-k]-O[k])) for k in range(n+1)) for n in range(N)))
n,k,x=sp.symbols('n k t'); h=sp.Rational(1,2)
P=2*(2*n-1)*(a*(n-1)**2+a*(n-1)+b); Q=4*c*(n-1)*(2*n-3)*(2*n-1)
# Zeilberger certificate for t(n,k): ratios t(n-1,k)/t, t(n-2,k)/t, t(n,k+1)/t
r1=-(k-n)**2/(4*(2*n-1)*(2*k-2*n+1)); r2=(k-n)**2*(k-n+1)**2/(16*(2*n-3)*(2*n-1)*(2*k-2*n+1)*(2*k-2*n+3)); rk=-(k-n)**2*(2*k+1)/((k+1)**2*(2*k-2*n+1))
g=-k**2*(2*k*n-2*k-2*n**2+3*n)/(2*k-2*n+1)
print('(2) certificate for v:', sp.simplify(n**3-P*r1+Q*r2-(rk*g.subs(k,k+1)-g))==0)
# check the ratios themselves at sample points
tt=lambda N_,K_: sp.factorial(2*N_)*sp.factorial(2*K_)*sp.factorial(2*N_-2*K_)/(sp.factorial(N_)*sp.factorial(K_)**3*sp.factorial(N_-K_)**3)
print('    ratios ok:', all(tt(N_-1,K_)/tt(N_,K_)==r1.subs({n:N_,k:K_}) and tt(N_,K_+1)/tt(N_,K_)==rk.subs({n:N_,k:K_}) and tt(N_-2,K_)/tt(N_,K_)==r2.subs({n:N_,k:K_}) for N_ in range(5,9) for K_ in range(0,N_-2)))
rho1=(x+n+h)**2/(x+n); rho2=(x+n+h)**2*(x+n-h)**2/((x+n)*(x+n-1)); sh=(x+n+1)/(x+1)*(x+h)**2/(x+n+h+1)**2
sig=x*(2*n+2*x+1)**2*(2*n**2+2*n*x-4*n-2*x+1)/(8*(n+x)*(n+x-1))
lhs=n**3-P*rho1/(8*(2*n-1))+Q*rho2/(64*(2*n-1)*(2*n-3))
print('(2) certificate for the linear form:', sp.simplify(lhs-sig-sh*sig.subs(x,x+1))==0)
mp.mp.dps=30
def ell(N_):
    R=lambda T: mp.rf(T+1,N_)/mp.rf(T+0.5,N_+1)**2
    return 4**N_*mp.factorial(2*N_)/mp.factorial(N_)*mp.nsum(lambda T:(-1)**int(T)*R(T),[0,mp.inf])
print('(3) linear form = 4G v - 16 s, n<=6:', [mp.nstr(ell(N_)-(4*mp.catalan*v[N_].numerator/v[N_].denominator-16*mp.mpf(s[N_].numerator)/s[N_].denominator),3) for N_ in range(7)])
