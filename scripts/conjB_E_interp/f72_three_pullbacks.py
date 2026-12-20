#!/usr/bin/env python3
"""(17,6,72) as a combination of three geometric pull-backs (lem:f72three, obs:f72combo(4)).
 (a) L_C o sqrt(Q) = sqrt(Q)(1-u^2)^{-1} L_Apery(u), x = u/Q, Q = 1+34u+u^2 (Apery with u=-w), symbolic on u^s;
 (b) sqrt(Q)/(1-u^2) = (1/2)((1-32x)^{-1/2}+(1-36x)^{-1/2}) (series in u, to u^20);
 (c) R^Ap_n == r_n mod v^3 and r_n == R^(8)_n + R^(9)_n - R^Ap_n mod v^4: exactly over Q for n<=10, mod 2^61-1 for n<=30;
 (d) Apery's deformed A_n as a combination of Gamma sums sum_k C(N,K)^{o2} [Gamma_{1+lam}(n+k)/(Gamma_lam(k)Gamma_1(n))]^2,
     lam in {1/2,1,3/2,2} (rank test mod 2^61-1, n<=16);
 (e) additivity of the (DL_p) constants: -2/9 - 1/6 - (-17/18) = 5/9."""
import sys
from fractions import Fraction as Fr
import sympy as sp
out=[]
def say(*a):
    s=' '.join(map(str,a)); print(s,flush=True); out.append(s)
u,s,th=sp.symbols('u s th')
Qt=1+34*u+u**2; x=u/Qt
dl=sp.cancel(u*sp.diff(x,u)/x)
def thx(f): return sp.cancel((u*sp.diff(f,u)+(s+u*sp.diff(Qt,u)/(2*Qt))*f)/dl)   # f stands for f*u^s*sqrt(Q)
t=[sp.Integer(1)]
for i in range(3): t.append(thx(t[-1]))
def ap(poly):
    cs=sp.Poly(sp.expand(poly),th).all_coeffs()[::-1]
    return sum(ci*t[i] for i,ci in enumerate(cs))
LC=t[3]+x*ap(-2*(2*th+1)*(17*th**2+17*th+6))+x**2*ap(288*(th+1)*(2*th+1)*(2*th+3))
LAp=s**3+(2*s+1)*(17*s**2+17*s+5)*u+(s+1)**3*u**2
say('(a) operator identity:',sp.cancel(LC-LAp/(1-u**2))==0)
lhs=sp.Rational(1,2)*(1/sp.sqrt(1-32*x)+1/sp.sqrt(1-36*x))
say('(b) defect identity:',sp.expand(sp.series(lhs-sp.sqrt(Qt)/(1-u**2),u,0,20).removeO())==0)
Dg=4
def run(mod,NMAX):
    if mod is None:
        c=lambda a: Fr(a); red=lambda a: a; iv=lambda a: 1/a
    else:
        c=lambda a: (a.numerator*pow(a.denominator,-1,mod)%mod) if isinstance(a,Fr) else a%mod
        red=lambda a: a%mod; iv=lambda a: pow(a,mod-2,mod)
    ps=lambda a: [c(a)]+[c(0)]*3
    lin=lambda a,b: [c(a),c(b),c(0),c(0)]
    add=lambda X,Y: [red(a+b) for a,b in zip(X,Y)]
    sub=lambda X,Y: [red(a-b) for a,b in zip(X,Y)]
    def sc(k,X): k=c(k); return [red(k*a) for a in X]
    def mul(X,Y):
        r=[c(0)]*Dg
        for i in range(Dg):
            for j in range(Dg-i): r[i+j]=red(r[i+j]+X[i]*Y[j])
        return r
    def inv(X):
        r=[c(0)]*Dg; r[0]=iv(X[0])
        for n in range(1,Dg): r[n]=red(-sum(X[k]*r[n-k] for k in range(1,n+1))*r[0])
        return r
    dv=lambda X,Y: mul(X,inv(Y))
    def rec3(A,B,C):
        g=[ps(1)]
        for n in range(1,NMAX+1):
            N=lin(n,1); M=lin(n-1,1)
            rhs=mul(mul(sub(sc(2,N),ps(1)),add(sc(A,mul(N,M)),ps(B))),g[n-1])
            if n>=2: rhs=sub(rhs,sc(C,mul(mul(M,M),mul(M,g[n-2]))))
            g.append(dv(rhs,mul(N,mul(N,N))))
        return g
    rho=[ps(1)]
    for n in range(1,NMAX+1):
        N=lin(n,1); M=lin(n-1,1)
        rhs=mul(add(sc(17,mul(N,M)),ps(6)),rho[n-1])
        if n>=2: rhs=sub(rhs,sc(72,mul(mul(M,M),rho[n-2])))
        rho.append(dv(rhs,mul(N,N)))
    beta=[ps(1)]
    for n in range(1,NMAX+1): beta.append(mul(beta[-1],dv(sc(2,lin(2*n-1,2)),lin(n,1))))
    r=[mul(beta[n],rho[n]) for n in range(NMAX+1)]
    def bx(X,j):
        rr=ps(1); f=1
        for i in range(j): rr=mul(rr,sub(X,ps(i))); f*=i+1
        return sc(Fr(1,f),rr)
    def Rq(g,lam,n):
        X=lin(2*n,2); s_=ps(0)
        for k in range(n+1): s_=add(s_,sc(lam**(n-k),mul(sub(bx(X,n-k),bx(X,n-k-1) if n-k>=1 else ps(0)),g[k])))
        return s_
    def RAp(g,n):
        a=lin(Fr(2*n-1,2),1); Pc=[ps(1)]
        for j in range(n):
            t_=sub(mul(a,sc(34,Pc[j])),sc(34*j,Pc[j]))
            if j>=1: t_=add(t_,sub(mul(a,sc(2,Pc[j-1])),sc(j-1,Pc[j-1])))
            Pc.append(sc(Fr(1,j+1),t_))
        s_=ps(0)
        for k in range(n+1):
            j=n-k; s_=add(s_,sc((-1)**k,mul(sub(Pc[j],Pc[j-2] if j>=2 else ps(0)),g[k])))
        return s_
    dm,az,apr=rec3(10,4,64),rec3(7,3,81),rec3(17,5,1)
    bad=[]
    for n in range(NMAX+1):
        RA=RAp(apr,n)
        if any(sub(add(Rq(dm,8,n),sub(Rq(az,9,n),RA)),r[n])) or any(sub(RA,r[n])[:3]): bad.append(n)
    return bad
say('(c) exact over Q, n<=10, failures:',run(None,10))
say('(c) mod 2^61-1, n<=30, failures:',run((1<<61)-1,30))
# (d)
P=(1<<61)-1
sys.path.insert(0,'.')
def G(cc,n):
    r=[1,0,0,0]
    for i in range(1,n+1):
        y=[i,cc%P,0,0]; z=[0]*4
        for a in range(4):
            for b in range(4-a): z[a+b]=(z[a+b]+r[a]*y[b])%P
        r=z
    return r
def m4(X,Y):
    z=[0]*4
    for a in range(4):
        for b in range(4-a): z[a+b]=(z[a+b]+X[a]*Y[b])%P
    return z
def i4(X):
    r=[0]*4; r[0]=pow(X[0],P-2,P)
    for n in range(1,4): r[n]=(-sum(X[k]*r[n-k] for k in range(1,n+1))*r[0])%P
    return r
fr=lambda a,b=1: a*pow(b,P-2,P)%P
def T(lam,n):
    s_=[0]*4
    for k in range(n+1):
        B=m4(G(1,n),i4(m4(G(lam,k),G(1-lam,n-k))))
        C=m4(G(1+lam,n+k),i4(m4(G(lam,k),G(1,n))))
        t_=m4(m4(B,B),m4(C,C)); s_=[(a+b)%P for a,b in zip(s_,t_)]
    return s_
A=[[1,0,0,0]]
for n in range(1,17):
    N=[n,1,0,0]; M=[n-1,1,0,0]
    rhs=m4(m4([(2*n-1)%P,2,0,0],[(17*n*(n-1)+5)%P,(17*(2*n-1))%P,17,0]),A[n-1])
    if n>=2: rhs=[(a-b)%P for a,b in zip(rhs,m4(m4(M,m4(M,M)),A[n-2]))]
    A.append(m4(rhs,i4(m4(N,m4(N,N)))))
W=[(fr(1,2),fr(7,36)),(1,fr(31,24)),(fr(3,2),fr(-7,12)),(2,fr(7,72))]
ok=all(all((sum(w*T(l,n)[d] for l,w in W)-A[n][d])%P==0 for d in range(4)) for n in range(17))
say('(d) Apery: A_n == (7/36)T^(1/2) + (31/24)T^(1) - (7/12)T^(3/2) + (7/72)T^(2) mod v^4, n<=16:',ok)
say('(e) -2/9 - 1/6 - (-17/18) =',Fr(-2,9)+Fr(-1,6)+Fr(17,18))
with open(sys.argv[1] if len(sys.argv)>1 else 'data/anomalous/outside/conjB_f72_three_pullbacks.txt','w') as fh: fh.write('\n'.join(out)+'\n')
