"""obs:jetrow: test of an interpolation r_{mp-1}(pv) = r_{m-1}(v) d(m-1+v) mod (p^4,v^4) (with h == 1 mod p^3): Hermite interpolation of
the Taylor data of d at w = 0..n-1 predicts w = n?  Prints the p-adic valuation of the error in the four Taylor coefficients.
Usage: python3 conjB_lucas_interp.py a b c p Mmax"""
import sys; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
K=4
def mul(P,Q): 
    R=[Fr(0)]*K
    for i in range(K):
        for j in range(K-i): R[i+j]+=P[i]*Q[j]
    return R
def inv(P):
    R=[Fr(0)]*K; R[0]=1/P[0]
    for k in range(1,K): R[k]=-sum(P[i]*R[k-i] for i in range(1,k+1))/P[0]
    return R
def lin(c0,c1): P=[Fr(0)]*K; P[0]=Fr(c0); P[1]=Fr(c1); return P
def seq(a,b,c,N,scale):
    """r_n(scale*v) mod v^4, n<N"""
    r=[lin(1,0)]; rm1=[Fr(0)]*K; prev2=rm1; prev=r[0]
    for n in range(1,N):
        x=lin(n,scale)            # n + scale v
        x1=lin(n-1,scale)
        q=[a*t for t in mul(x1,x1)]; q=[q[i]+a*x1[i] for i in range(K)]; q[0]+=b
        al=mul([2*t for t in lin(2*n-1,2*scale)],q)
        be=[4*c*t for t in mul(mul(x1,lin(2*n-3,2*scale)),lin(2*n-1,2*scale))]
        num=[u-w for u,w in zip(mul(al,prev),mul(be,prev2))]
        val=mul(num,inv(mul(mul(x,x),x)))
        r.append(val); prev2,prev=prev,val
    return r
def md(x,m): return x.numerator*pow(x.denominator,-1,m)%m
a,b,c=map(int,sys.argv[1:4]); p=int(sys.argv[4]); Mm=int(sys.argv[5])
mod=p**4
rp=seq(a,b,c,Mm*p+1,p)      # r_n(pv)
r1=seq(a,b,c,Mm+1,1)        # r_m(v)
# E_m(v) = B_m(v)/r_{m-1}(v), Taylor data of dd(w) at w=m-1
data=[]
for m in range(1,Mm+1):
    Bm=rp[m*p-1]; E=mul(Bm,inv(r1[m-1]))
    data.append([md(t,mod) for t in E])
# Hermite interpolation mod p^4 is awkward; use exact rationals of E then Newton/Hermite over Q
dataQ=[]
for m in range(1,Mm+1):
    dataQ.append(mul(rp[m*p-1],inv(r1[m-1])))
import sympy
w=sympy.Symbol('w')
def hermite(nodes):
    # conditions: poly^(j)(node)/j! = coeff j
    n=len(nodes)*K
    cs=sympy.symbols('c0:%d'%n)
    P=sum(cs[i]*w**i for i in range(n))
    eqs=[]
    for t,(nd,co) in enumerate(nodes):
        for j in range(K):
            eqs.append(sympy.Eq(sympy.diff(P,w,j).subs(w,nd)/sympy.factorial(j),sympy.Rational(co[j].numerator,co[j].denominator)))
    sol=sympy.solve(eqs,cs)
    return sympy.expand(P.subs(sol))
for n in range(1,Mm):
    nodes=[(m-1,dataQ[m-1]) for m in range(1,n+1)]
    Pn=hermite(nodes)
    # predict node n (w=n), i.e. m=n+1
    pred=[sympy.diff(Pn,w,j).subs(w,n)/sympy.factorial(j) for j in range(K)]
    act=dataQ[n]
    diffs=[]
    for j in range(K):
        d=sympy.Rational(act[j].numerator,act[j].denominator)-pred[j]
        if d==0: diffs.append(99); continue
        v=sympy.multiplicity(p,d.p)-sympy.multiplicity(p,d.q)
        diffs.append(v)
    print('dd: nodes 0..%d -> predict w=%d: valuations of error'%(n-1,n),diffs,flush=True)
