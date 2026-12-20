"""(17,6,72) block method, start-up case j=1: X_p = 8p^2(sigma_p A_{p-1} - g_p S_{p-1}) == -8 q_p(8) + (20/3) p^2 B_{p-3} mod p^3 (equivalent to p^3E_p == 8 + (20/3)p^3B mod p^4); prints the p-adic valuation of the difference (>=3 means it holds)."""
from fractions import Fraction as Fr
from math import comb
import sympy as sp
for p in (13,17,19):
    n=p+1
    g=[Fr((-1)**k*sum(comb(k,s)**3 for s in range(k+1))) for k in range(n)]
    sig=[Fr(0),Fr(1)]
    for k in range(2,n): sig.append((-(7*k*k-7*k+2)*sig[k-1]+8*(k-1)**2*sig[k-2])/(k*k))
    A=sum(g[i-1]/i for i in range(1,p)); S=sum(sig[i-1]/i for i in range(1,p))
    X=8*p*p*(sig[p]*A-g[p]*S)
    q8=Fr(8**(p-1)-1,p); B=sp.Rational(sp.bernoulli(p-3)); B=Fr(int(B.p),int(B.q))
    d=X-(-8*q8+Fr(20,3)*p*p*B)
    num,den=d.numerator,d.denominator; v=0
    while num%p==0: num//=p; v+=1
    while den%p==0: den//=p; v-=1
    print(p,'v(X_p - target) =',v)
