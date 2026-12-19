"""Round 18: Leg54 at 1/8748, good side w0=-1/8640, alpha=18, beta=162. Valuations of S_p - c T_p (first part tests c = sqrt(Q)).
With c = A/alpha: v_p = 2 at 204 and 1 at 217 of the 422 primes 23<=p<3000 (characters of the two truncations agree / differ)."""
import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import SERIES, load
from fractions import Fraction as Fr
from math import comb, factorial
from sympy import sqrt_mod
i=61; fam,z,A,B,D=SERIES[i]; print(fam,z,A,B,D)
w0=Fr(-1,8640); al=18; be=162
def md(x,M): x=Fr(x); return x.numerator*pow(x.denominator,-1,M)%M
def sqrt5(p,M):
    r=int(sqrt_mod(5,p)); # hensel
    k=1
    while p**k<M:
        k*=2; P=p**k; r=(r-(r*r-5)*pow(2*r,-1,P))%P
    return r%M
out=[]
for p,ch,S,L in load(i):
    if p<20 or p>400: continue
    if pow(5,(p-1)//2,p)!=1: continue
    P=p**4
    g=1; T=0; wn=1; w=md(w0,P)
    for n in range(p):
        T=(T+(al+be*n)*g*wn)%P
        g=g*(2*n+2)*(2*n+1)//((n+1)**2)*(3*n+3)*(3*n+2)*(3*n+1)//((n+1)**3) if False else comb(2*(n+1),n+1)*factorial(3*(n+1))//factorial(n+1)**3
        wn=wn*w%P
    s5=sqrt5(p,P)
    for sg in (1,-1):
        sq=9*pow(4*sg*s5,-1,P)%P
        d=(S-sq*T)%P
        v=0; x=d
        while x%p==0 and v<4: x//=p; v+=1
        out.append((p,sg,ch,v))
print(out[:40])
