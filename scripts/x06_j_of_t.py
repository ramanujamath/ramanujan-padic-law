# j(t) on X_0(6) for t = eta1^4 eta6^8/(eta2^8 eta3^4): solves A(t) = j*B(t) from q-expansions (sympy, ~1 min).
from sympy import *
q,T=symbols('q T'); N=40
def eta_prod(k,N):  # prod (1-q^{kn})
    p=1
    for n in range(1,N//k+1): p=expand(p*(1-q**(k*n)));p=series(p,q,0,N).removeO() if False else sum(p.coeff(q,i)*q**i for i in range(N))
    return p
def trunc(e): e=expand(e); return sum(e.coeff(q,i)*q**i for i in range(N))
def mul(a,b): return trunc(a*b)
def inv(a):
    c=[a.coeff(q,i) for i in range(N)]; b=[Rational(1,c[0])]+[0]*(N-1)
    for n in range(1,N): b[n]=-sum(c[k]*b[n-k] for k in range(1,n+1))/c[0]
    return sum(b[i]*q**i for i in range(N))
def pw(a,e):
    r=1
    for _ in range(abs(e)): r=mul(r,a)
    return r if e>=0 else inv(r)
P={k:eta_prod(k,N) for k in (1,2,3,6)}
t=trunc(q*mul(mul(pw(P[1],4),pw(P[6],8)),inv(mul(pw(P[2],8),pw(P[3],4)))))
E4=1+240*sum(divisor_sigma(n,3)*q**n for n in range(1,N))
Delta=trunc(q*pw(P[1],24))
j=trunc(mul(pw(E4,3),inv(Delta/q))/q) if False else None
# j*q = E4^3/(Delta/q): work with jq = q*j to stay in power series
jq=mul(pw(E4,3),inv(trunc(Delta/q)))
# find A,B deg<=12 with B(t)*jq - q*A(t) = 0
tp=[1]
for i in range(13): tp.append(mul(tp[-1],t))
a=symbols('a0:13'); b=symbols('b0:13')
expr=trunc(sum(b[i]*mul(tp[i],jq) for i in range(13)) - sum(a[i]*trunc(q*tp[i]) for i in range(13)))
eqs=[expr.coeff(q,i) for i in range(N-2)]


M=Matrix([[ex.coeff(v) for v in a+b] for ex in eqs])
ns=M.nullspace()
print(len(ns))
v=ns[0]; v=v/ v[[i for i in range(26) if v[i]!=0][-1]]
A=sum(v[i]*T**i for i in range(13)); B=sum(v[13+i]*T**i for i in range(13))
print('A=',factor(A)); print('B=',factor(B)); print('A-1728B=',factor(A-1728*B))
