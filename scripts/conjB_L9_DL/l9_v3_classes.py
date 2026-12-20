"""L9, the v^3 term in all three classes mod 3 (prop:L9V in sec/digits.tex).
(a) closed form  y~_{3s+c} = (-1)^{s+c-1} Ah_{3s+c} sum_t 1/((3t+c)^3 Ah_{3t+c}),  Ah_{3t+c}=(3t+c)!/(3^c prod_{j<=t}(3j+c)^3), Ah_{3t}=b_t;
(b) shifted Jacobsthal: F(n)=Ah_{np}(1+pQ)^n/(Ah_n J_g(n/3)) is constant mod p^4 (relative) on each class, n<p;
(c) the block identity (*) follows from (V1)-(V3) of thm:DLleg54red (symbolic), and holds exactly at p=11,13,17, 1<=k<=p-4;
(d) middle digits: each correction term has valuation >= 4 (p=11,13,17);
(e) (B1) p^3 y_p == y_1 + 2/3 p^3 B, (B2) p^3 y_{2p} == y_2 - 2 p^3 B mod p^4, 11<=p<200."""
from fractions import Fraction as Fr
from math import factorial, comb
from sympy import bernoulli, primerange
import sympy as sp
def vp(x,p):
    if x==0: return 99
    x=Fr(x); v=0;a,b=x.numerator,x.denominator
    while a%p==0: a//=p; v+=1
    while b%p==0: b//=p; v-=1
    return v
def ysq(M):
    y=[Fr(0)]*(M+1)
    for k in range(1,M+1): y[k]=(Fr((-1)**(k-1)*3**k,k)-27*(k-1)*(k-2)*(y[k-3] if k>=3 else 0))/Fr(k*k)
    return y
def Ahat(n):
    c=n%3; t=n//3; P=1
    for j in range(1,t+1): P*=3*j+c
    return Fr(factorial(n),3**c*P**3) if c else Fr(factorial(n),27**t*factorial(t)**3)
phi=lambda x:x**3-x
# (a)
y=ysq(60)
ok=True
for K in range(1,61):
    s,c=divmod(K,3)
    S=sum(1/(Fr(3*t+c)**3*Ahat(3*t+c)) for t in range(0 if c else 1,s+1))
    ok&= y[K]==3**K*(-1)**(s+c-1)*Ahat(K)*S
print('(a) closed form, K<=60:',ok)
# (b)
res=[]
for p in primerange(11,42):
    Q=Fr(3**(p-1)-1,p); B=Fr(str(bernoulli(p-3))); J=lambda x: 1-p**3*B/3*(phi(3*x)/3-phi(x))
    for c in (0,1,2):
        F=[Ahat(n*p)*(1+p*Q)**n/(Ahat(n)*J(Fr(n,3))) for n in range(max(c,3) if c==0 else c,p,3)]
        res.append(all(vp(f/F[0]-1,p)>=4 for f in F))
print('(b) shifted Jacobsthal, 11<=p<42:',all(res))
# (c) symbolic
P,k,q,B,c1,c2,c2p,d0,d1,d2=sp.symbols('P k q B c1 c2 c2p d0 d1 d2')
kap=sp.Rational(26,81)*P**3*B
def tr(e,d=4):
    e=sp.expand(e); return sp.expand(sum(e.coeff(P,i)*P**i for i in range(d)))
Jinv=lambda x: 1+P**3*B/3*(phi(3*x)/3-phi(x))
Lam=lambda kk: tr(sum(sp.expand_func(sp.binomial(kk,i))*(P*q)**i for i in range(4))*Jinv(kk/sp.Integer(3)))
Q27=3*q+3*P*q**2+P**2*q**3
Xi1=(P**3*k**3/27*c1+P**2*k**3/(27*(k+1))*(c2+P*k*(c2p-Q27*c2)/3)
     +P*k**3/(27*(k+1)*(k+2))*(d0+P*k/3*(d1-Q27*d0)+P**2*k**2/18*(2*d2-2*Q27*d1+Q27**2*d0)))
num=tr(sp.cancel((Lam(k)*Xi1-k**3*(kap*(3*k+7)*(k+3)-(Lam(k+3)-1))/((k+1)*(k+2)*(k+3)))*(k+1)*(k+2)*(k+3)/k**3))
V1=sp.solve(sp.Eq((d0+2*P*c2+2*P**2*c1)/2,-sp.Rational(27,2)*q-sp.Rational(27,2)*P*q**2+P**2*(sp.Rational(55,3)*B-sp.Rational(9,2)*q**3)),d0)[0]
V2=sp.solve(sp.Eq(d1+3*c2+P*(9*c1+2*c2p),-sp.Rational(81,2)*q**2+P*(30*B-162*q**3)),d1)[0]
V3=sp.solve(sp.Eq(d2+9*c1+3*c2p,-24*B-sp.Rational(81,2)*q**3),d2)[0]
e0,e1,e2=sp.symbols('e0 e1 e2')
print('(c) (*) after (V1)-(V3):',tr(num.subs({d0:V1+P**3*e0,d1:V2+P**2*e1,d2:V3+P*e2}))==0)
def Xi(X,p):
    tot=Fr(1); term=Fr(1)
    for r in range(1,p):
        term=term*Fr((X+3*(r-1))**3,(X+3*r-2)*(X+3*r-1)*(X+3*r)); tot+=term
    return tot
oks=[]
for p in (11,13,17):
    Q=Fr(3**(p-1)-1,p); Bn=Fr(str(bernoulli(p-3))); kp=Fr(26,81)*p**3*Bn
    J=lambda x: 1-p**3*Bn/3*(phi(3*x)/3-phi(x)); L=lambda kk:(1+p*Q)**kk/J(Fr(kk,3))
    for kk in range(1,p-3):
        oks.append(vp(L(kk)*(Xi(p*kk,p)-1)-Fr(kk)**3*(kp*(3*kk+7)*(kk+3)-L(kk+3)+1)/((kk+1)*(kk+2)*(kk+3)),p)>=4)
print('(c) (*) exactly at p=11,13,17:',all(oks))
# (d) middle digits
worst=99
for p in (11,13,17):
    N=(p-1)*p+3; Ah=[Ahat(n) for n in range(N+1)]; Phi={0:Fr(0)}
    for c in (0,1,2):
        s_=Fr(0)
        for n in range(c,N+1,3):
            if n==0: continue
            s_+=1/(Fr(n)**3*Ah[n]); Phi[n]=s_
    for m in range(1,p):
        for n in range(1,m*p+1):
            if n%p==0: continue
            kk=n//p
            while kk%3!=((n%3)*p)%3: kk-=1
            P0=Phi[p*kk] if kk>0 else Fr(0)
            worst=min(worst,vp(comb(m*p,n)*Fr(3)**(m*p)*p**3*Ah[n]*(Phi[n]-P0)/Fr(3)**n*Fr(3)**n/Fr(3)**n,p))
print('(d) middle-digit corrections, min valuation:',worst)
# (e)
y=ysq(400); bad=[]
for p in primerange(11,200):
    Bn=Fr(str(bernoulli(p-3)))
    if vp(p**3*y[p]-y[1]-Fr(2,3)*p**3*Bn,p)<4 or vp(p**3*y[2*p]-y[2]+2*p**3*Bn,p)<4: bad.append(p)
print('(e) (B1),(B2) at 11<=p<200, failures:',bad)
