#!/usr/bin/env python3
"""(17,6,72): the v^3 term cancels between the Domb pull-back and the Franel transform (lem:f72combo, obs:f72combo).
 (a) operator identities L_C o (1+lam w) = (1-lam w)^{-1} L_good, x = w/(1+lam w)^2, for (lam, good) = (8, Domb (10,4,64,0))
     and (9, (7,3,81,0)), symbolic on w^s (L_C = C-family (17,6,72), L_C(x^v sum r_n x^n) = v^3 x^v);
 (b) Lagrange: [x^{n+v}] w^{k+v}(1+lam w) = lam^{n-k}(C(2n+2v,n-k)-C(2n+2v,n-k-1)) (series check, n<=8);
 (c) r_n == 2 R_n - beta_n T_n mod v^4 for both pairs (Domb/6A at 8, (7,3,81,0)/(10,3,9) at 9), and R_n == r_n mod v^3:
     exactly over Q for n<=10, modulo 2^61-1 for n<=30;
 (d) Domb's deformed D_k == (4 S^{(1/2)}_k - S^{(0)}_k)/3 mod v^4 (Gamma sums as in lem:interp6A4), rank test k<=14;
 (e) the pure Domb double sums (outer lambda, inner lambda', mu free) give no interpolation of r_n mod v^4 (n<=10);
 (f) deformed Lucas congruences (DL_p shape) for the good families Domb, (7,3,81,0), Apery, h = eta p^3 B_{p-3},
     eta = -2/9, -1/6, -17/18, at 11<=p<=37, m<=min(6,p-1)."""
import sys, random
from fractions import Fraction as Fr
from math import comb
out=[]
def say(*a):
    s=' '.join(map(str,a)); print(s,flush=True); out.append(s)
Dg=4
# ---------- power series mod v^4 over a ring given by (add, mul, inv) ----------
class Ring:
    def __init__(self,mod=None): self.mod=mod
    def c(self,a):
        if self.mod is None: return Fr(a)
        if isinstance(a,Fr): return a.numerator*pow(a.denominator,-1,self.mod)%self.mod
        return a%self.mod
    def red(self,a): return a if self.mod is None else a%self.mod
    def inv(self,a): return 1/a if self.mod is None else pow(a,self.mod-2,self.mod)
def mk(R):
    def ps(a): return [R.c(a)]+[R.c(0)]*(Dg-1)
    def lin(a,b): return [R.c(a),R.c(b)]+[R.c(0)]*(Dg-2)
    def add(x,y): return [R.red(a+b) for a,b in zip(x,y)]
    def sub(x,y): return [R.red(a-b) for a,b in zip(x,y)]
    def sc(c,x): c=R.c(c); return [R.red(c*a) for a in x]
    def mul(x,y):
        r=[R.c(0)]*Dg
        for i in range(Dg):
            if x[i]==0: continue
            for j in range(Dg-i): r[i+j]=R.red(r[i+j]+x[i]*y[j])
        return r
    def inv(x):
        a0=R.inv(x[0]); r=[R.c(0)]*Dg; r[0]=a0
        for n in range(1,Dg): r[n]=R.red(-sum(x[k]*r[n-k] for k in range(1,n+1))*a0)
        return r
    def dv(x,y): return mul(x,inv(y))
    def pw(x,k):
        r=ps(1)
        for _ in range(k): r=mul(r,x)
        return r
    return ps,lin,add,sub,sc,mul,dv,pw
def sequences(R,NMAX):
    ps,lin,add,sub,sc,mul,dv,pw=mk(R)
    def rec3(A,B,C,Dd):   # (N)^3 g_n = (2N-1)(A N(N-1)+B) g_{n-1} - (N-1)(C(N-1)^2+Dd) g_{n-2}, N=n+v
        g=[ps(1)]
        for n in range(1,NMAX+1):
            N=lin(n,1); M=lin(n-1,1)
            rhs=mul(mul(sub(sc(2,N),ps(1)),add(sc(A,mul(N,M)),ps(B))),g[n-1])
            if n>=2: rhs=sub(rhs,mul(mul(M,add(sc(C,mul(M,M)),ps(Dd))),g[n-2]))
            g.append(dv(rhs,pw(N,3)))
        return g
    def rec2(A,B,C):      # N^2 g_n = (A N(N-1)+B) g_{n-1} - C (N-1)^2 g_{n-2}
        g=[ps(1)]
        for n in range(1,NMAX+1):
            N=lin(n,1); M=lin(n-1,1)
            rhs=mul(add(sc(A,mul(N,M)),ps(B)),g[n-1])
            if n>=2: rhs=sub(rhs,sc(C,mul(mul(M,M),g[n-2])))
            g.append(dv(rhs,mul(N,N)))
        return g
    beta=[ps(1)]
    for n in range(1,NMAX+1): beta.append(mul(beta[-1],dv(sc(2,lin(2*n-1,2)),lin(n,1))))
    return rec2,rec3,beta
def combo_check(R,NMAX):
    ps,lin,add,sub,sc,mul,dv,pw=mk(R)
    rec2,rec3,beta=sequences(R,NMAX)
    r=[mul(beta[n],x) for n,x in enumerate(rec2(17,6,72))]
    def binomX(X,j):
        rr=ps(1); f=1
        for i in range(j): rr=mul(rr,sub(X,ps(i))); f*=i+1
        return sc(Fr(1,f),rr)
    def Rquad(g,lam,n):
        X=lin(2*n,2); s=ps(0)
        for k in range(n+1):
            K=sub(binomX(X,n-k),binomX(X,n-k-1) if n-k>=1 else ps(0))
            s=add(s,sc(lam**(n-k),mul(K,g[k])))
        return s
    def Tmob(g,lam,n):
        s=ps(0)
        for k in range(n+1):
            C=ps(1); f=1
            for i in range(k+1,n+1): C=mul(C,lin(i,1))
            for i in range(1,n-k+1): f*=i
            s=add(s,sc(Fr((-1)**k*lam**(n-k),f),mul(C,g[k])))
        return s
    pairs={8:(rec3(10,4,64,0),rec2(7,2,-8)),9:(rec3(7,3,81,0),rec2(10,3,9))}
    res={}
    for lam,(good,good2) in pairs.items():
        bad=[]
        for n in range(NMAX+1):
            Rq=Rquad(good,lam,n); T=Tmob(good2,lam,n)
            e1=sub(sub(sc(2,Rq),mul(beta[n],T)),r[n]); e2=sub(Rq,r[n])
            if any(e1) or any(e2[:3]): bad.append(n)
        res[lam]=bad
    return res
# (a) operator identities
try:
    import sympy as sp
    w,s=sp.symbols('w s')
    def opcheck(lam,A,B,C,a,b,c):
        x=w/(1+lam*w)**2; dl=sp.simplify(w*sp.diff(sp.log(x),w))
        thx=lambda f: sp.simplify(w*sp.diff(f,w)/dl)
        f=(1+lam*w)*w**s; t=[f]
        for i in range(3): t.append(thx(t[-1]))
        th=sp.symbols('th')
        def ap(poly):
            cs=sp.Poly(sp.expand(poly),th).all_coeffs()[::-1]
            return sum(ci*t[i] for i,ci in enumerate(cs))
        LC=t[3]+x*ap(-2*(2*th+1)*(a*th**2+a*th+b))+x**2*ap(4*c*(th+1)*(2*th+1)*(2*th+3))
        Lg=s**3*w**s-(2*s+1)*(A*s**2+A*s+B)*w**(s+1)+C*(s+1)**3*w**(s+2)
        return sp.simplify(LC-Lg/(1-lam*w))==0
    say('(a) L_C o (1+8w) = (1-8w)^{-1} L_Domb, x=w/(1+8w)^2:',opcheck(8,10,4,64,17,6,72))
    say('(a) L_C o (1+9w) = (1-9w)^{-1} L_(7,3,81,0), x=w/(1+9w)^2:',opcheck(9,7,3,81,17,6,72))
    # (b) Lagrange with real exponent: compare series of x^{-v} w^{k+v}(1+lam w) in x
    vv=sp.symbols('v'); X=sp.symbols('X')
    ok=True
    for lam in (8,9):
        # w(X) = X phi(w), phi=(1+lam w)^2: series of w in X
        W=sp.Integer(0)
        for _ in range(10): W=sp.series(X*(1+lam*W)**2,X,0,9).removeO()
        for k in range(0,3):
            F=sp.series(W**k*(W/X)**vv*(1+lam*W),X,0,9-k).removeO()
            for n in range(k,8):
                lhs=sp.expand(F.coeff(X,n-k) if k>0 else F.coeff(X,n))
                lhs=sp.expand(sp.series(W**k*(W/X)**vv*(1+lam*W),X,0,n+1).removeO().coeff(X,n))
                rhs=lam**(n-k)*(sp.binomial(2*n+2*vv,n-k)-(sp.binomial(2*n+2*vv,n-k-1) if n-k>=1 else 0))
                if sp.simplify(sp.expand_func(lhs-rhs))!=0: ok=False
    say('(b) Lagrange coefficient formula (lam=8,9, k<=2, n<=7):',ok)
except ImportError:
    say('(a),(b) skipped: sympy not installed')
# (c)
say('(c) exact over Q, n<=10, failures:',combo_check(Ring(None),10))
say('(c) mod 2^61-1, n<=30, failures:',combo_check(Ring((1<<61)-1),30))
# (d), (e) rank tests mod P
P=(1<<61)-1; RP=Ring(P)
ps,lin,add,sub,sc,mul,dv,pw=mk(RP)
from functools import lru_cache
@lru_cache(None)
def Gc(c,n):
    r=ps(1)
    for i in range(1,n+1): r=mul(r,[i,c%P,0,0])
    return tuple(r)
G=lambda c,n: list(Gc(c%P,n))
def rank_solve(cols,target):
    m=len(target); n=len(cols)
    A=[[cols[j][i] for j in range(n)]+[target[i]] for i in range(m)]
    row=0; piv=[]
    for col in range(n+1):
        pr=next((i for i in range(row,m) if A[i][col]%P),None)
        if pr is None: continue
        A[row],A[pr]=A[pr],A[row]; iv=pow(A[row][col],P-2,P); A[row]=[a*iv%P for a in A[row]]
        for i in range(m):
            if i!=row and A[i][col]:
                f=A[i][col]; A[i]=[(a-f*b)%P for a,b in zip(A[i],A[row])]
        piv.append(col); row+=1
        if row==m: break
    sol=[0]*n
    for i,cc in enumerate(piv):
        if cc<n: sol[cc]=A[i][n]
    return (n not in piv), len([cc for cc in piv if cc<n]), sol
def rat(x):
    for d in range(1,500):
        y=x*d%P
        if y<10**6: return str(Fr(y,d))
        if P-y<10**6: return str(Fr(-(P-y),d))
    return '?'
rec2,rec3,beta=sequences(RP,14)
domb=rec3(10,4,64,0)
fr_=lambda a,b=1: a*pow(b,P-2,P)%P
def innerD(lam1,mu,k):
    s=ps(0)
    for j in range(k+1):
        B=dv(G(lam1,k),mul(G(mu,j),G(lam1-mu,k-j)))
        t=mul(mul(B,B),dv(G(2*mu,2*j),mul(G(mu,j),G(mu,j))))
        t=mul(t,dv(G(2*lam1-2*mu,2*k-2*j),mul(G(lam1-mu,k-j),G(lam1-mu,k-j))))
        s=add(s,t)
    return s
target=sum((domb[k] for k in range(15)),[])
col=lambda mu: sum((innerD(1,mu,k) for k in range(15)),[])
cons,rk,sol=rank_solve([col(0),col(fr_(1,2))],target)
say('(d) Domb: D_k == w0 S^(0)_k + w1 S^(1/2)_k mod v^4, k<=14:',cons,'weights',[rat(x) for x in sol])
cons,rk,_=rank_solve([col(fr_(i,6)) for i in range(-6,13)],target)
say('(d) Domb: rank of the S^(mu) family (19 nodes):',rk,'consistent:',cons)
NM=10
rec2b,rec3b,betab=sequences(RP,NM)
r=[mul(betab[n],x) for n,x in enumerate(rec2b(17,6,72))]
def outer(lam,n,k):
    t=dv(G(2,2*n),mul(G(1-lam,n-k),G(1+lam,n+k+1)))
    return sc(pow(8,n-k,P),mul(t,[2*k+1,2*lam%P,0,0]))
def dcol(lam,lam1,mu):
    cs=[]
    for n in range(NM+1):
        s=ps(0)
        for k in range(n+1): s=add(s,mul(outer(lam,n,k),innerD(lam1,mu,k)))
        cs+=s
    return cs
tg=sum((r[n] for n in range(NM+1)),[])
vals=[fr_(i,6) for i in range(13)]
cons,rk,_=rank_solve([dcol(la,la,mu) for la in vals for mu in vals],tg)
say(f'(e) Domb double sums, lambda\'=lambda, 169 nodes, n<={NM}: consistent={cons}, rank={rk}, equations={len(tg)}')
random.seed(1)
cons,rk,_=rank_solve([dcol(random.choice(vals),random.choice(vals),random.choice(vals)) for _ in range(120)],tg)
say(f'(e) Domb double sums, lambda, lambda\', mu free, 120 nodes: consistent={cons}, rank={rk}')
# (f) good-family deformed Lucas congruences
def bern(n):
    Bs=[Fr(1)]
    for m in range(1,n+1): Bs.append(-sum(comb(m+1,k)*Bs[k] for k in range(m))/(m+1))
    return Bs[n]
RQ=Ring(None); ps,lin,add,sub,sc,mul,dv,pw=mk(RQ)
for name,(A,B,C,Dd),eta in [('Domb',(10,4,64,0),Fr(-2,9)),('(7,3,81,0)',(7,3,81,0),Fr(-1,6)),('Apery',(17,5,1,0),Fr(-17,18))]:
    res=[]
    for p in [11,13,17,19,23,29,31,37]:
        M=min(6,p-1); q=p**4
        _,rec3q,_=sequences(RQ,M*p); g=rec3q(A,B,C,Dd)
        h=eta*p**3*bern(p-3); H=[0,0,0,h]
        at=lambda m: [g[m*p][d]*p**d for d in range(Dg)]
        alpha=sub(mul(add(ps(1),H),at(1)),mul(add(ps(1),sc(h,pw(lin(1,1),3))),g[1]))
        ok=True
        for m in range(2,M+1):
            W=lin(m-1,1); sh=ps(0)
            for d in range(Dg): sh=add(sh,sc(alpha[d],pw(W,d)))
            dif=sub(mul(add(ps(1),H),at(m)),add(mul(add(ps(1),sc(h,pw(lin(m,1),3))),g[m]),mul(sh,g[m-1])))
            if any(x.numerator*pow(x.denominator,-1,q)%q for x in dif): ok=False; break
        res.append(f'{p}:{"ok" if ok else "FAIL"}')
    say(f'(f) {name}: (DL_p) shape with h = {eta} p^3 B_(p-3):',' '.join(res))
say('(f) additivity: 2(-2/9)-(-1) =',2*Fr(-2,9)+1,'and 2(-1/6)-(-8/9) =',2*Fr(-1,6)+Fr(8,9),'; eta for (17,6,72) in obs:DLall is 5/9')
# (g) the terms with p not dividing k are not small: p-adic valuations of the v^d coefficients at v -> pv
def pval(x,p):
    if x==0: return 99
    n,d,v=x.numerator,x.denominator,0
    while n%p==0: n//=p; v+=1
    while d%p==0: d//=p; v-=1
    return v
p=11
for m in (1,2):
    n=m*p
    _,rec3q,betaq=sequences(RQ,n); rec2q=sequences(RQ,n)[0]
    dm=rec3q(10,4,64,0); f6=rec2q(7,2,-8)
    X=lin(2*n,2); R1=ps(0); T1=ps(0)
    def bx(j):
        rr=ps(1); f=1
        for i in range(j): rr=mul(rr,sub(X,ps(i))); f*=i+1
        return sc(Fr(1,f),rr)
    for k in range(n+1):
        if k%p==0: continue
        R1=add(R1,sc(8**(n-k),mul(sub(bx(n-k),bx(n-k-1) if n-k>=1 else ps(0)),dm[k])))
        C=ps(1); f=1
        for i in range(k+1,n+1): C=mul(C,lin(i,1))
        for i in range(1,n-k+1): f*=i
        T1=add(T1,sc(Fr((-1)**k*8**(n-k),f),mul(C,f6[k])))
    a=[sc(2,R1)[d]*p**d for d in range(Dg)]; b=[mul(betaq[n],T1)[d]*p**d for d in range(Dg)]
    say(f'(g) p={p}, m={m}: v_p of the p-not-dividing-k parts of 2R_mp(pv), beta T_mp(pv), and their difference, by v-degree:',
        [pval(x,p) for x in a],[pval(x,p) for x in b],[pval(x-y,p) for x,y in zip(a,b)])
with open(sys.argv[1] if len(sys.argv)>1 else 'data/anomalous/outside/conjB_f72_pullback_combo.txt','w') as fh: fh.write('\n'.join(out)+'\n')
