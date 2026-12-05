"""Level 4 ((1/2)^3 family): checks of the Frobenius-matrix step and the weighted truncation.
For each rational series sum (A n + B) C(2n,n)^3 t^n (t = z/64) and primes 11 <= p < PMAX not dividing t, A, B:
  (i)  W g_0(t) = 0 and D_{2,p} = 0 in F_p,
  (ii) S_p == B chi(p) p - (8 t / (1-64t)) p^3 D_{3,p}   (mod p^4),
with g_j = [v^j] sum_{n<p} r_n(v) t^n mod p, r_n(v) = prod_{j<=2n}(2v+j)^3 / prod_{j<=n}(v+j)^6,
W = A theta + B, q_p the Fermat quotient of t, sigma_p = h_2/p, and
  D_{3,p} = (Wg3+Ag2) + q(Wg2+Ag1) + q^2/2 (Wg1+Ag0) + (q^3/6 - 3 sigma) Wg0.
Run: python3 check_level4_frobenius.py [PMAX]"""
import sys, math, sympy as sp
from fractions import Fraction as Fr
PMAX=int(sys.argv[1]) if len(sys.argv)>1 else 120
def modp(x,M): x=Fr(x); return (x.numerator*pow(x.denominator,-1,M))%M
def run(p,tb,A,B,D):
    gs=[[0]*p for _ in range(4)]
    for n in range(p):
        base=Fr(math.factorial(2*n)**3,math.factorial(n)**6); l=[Fr(0)]*4
        for k in range(1,4):
            l[k]=Fr((-1)**(k+1),k)*(3*2**k*sum(Fr(1,j**k) for j in range(1,2*n+1))-6*sum(Fr(1,j**k) for j in range(1,n+1)))
        e=[Fr(1),l[1],l[2]+l[1]**2/2,l[3]+l[1]*l[2]+l[1]**3/6]
        for k in range(4): gs[k][n]=base*e[k]
    t=modp(tb,p)
    val=[(sum(modp(c,p)*pow(t,n,p) for n,c in enumerate(g))%p, sum(modp(c,p)*n*pow(t,n,p) for n,c in enumerate(g))%p) for g in gs]
    W=lambda k:(A*val[k][1]+B*val[k][0])%p; g=lambda k:val[k][0]
    q=modp((Fr(tb)**(p-1)-1)/p,p); s=modp(sum(Fr(1,j*j) for j in range(1,p))/p,p); i2=pow(2,-1,p); i6=pow(6,-1,p)
    D3=(W(3)+A*g(2)+q*(W(2)+A*g(1))+q*q*i2*(W(1)+A*g(0))+(q**3*i6-3*s)*W(0))%p
    D2=(W(2)+A*g(1)+q*(W(1)+A*g(0))+q*q*i2*W(0))%p
    S=Fr(0); term=Fr(1)
    for n in range(p): S+=term*(A*n+B); term*=Fr((2*n+1)**3,(2*n+2)**3)*64*Fr(tb)
    M=p**4; lhs=(modp(S,M)-B*sp.kronecker_symbol(D,p)*p)%M
    ok=lhs%p**3==0 and (lhs//p**3)%p==(-8*t*pow(modp(1-64*Fr(tb),p),-1,p)*D3)%p
    return W(0)==0, D2==0, ok
for name,tb,A,B,D in [('4n+1',Fr(-1,64),4,1,-4),('6n+1, z=1/4',Fr(1,256),6,1,-4),('6n+1, z=-1/8',Fr(-1,512),6,1,-8),('42n+5',Fr(1,4096),42,5,-4)]:
    r=[run(p,tb,A,B,D) for p in sp.primerange(11,PMAX) if (tb.numerator*tb.denominator*A*B)%p]
    print(f"{name:14s} primes={len(r)}  Wg0=0:{all(x[0] for x in r)}  D2=0:{all(x[1] for x in r)}  weighted formula:{all(x[2] for x in r)}")
