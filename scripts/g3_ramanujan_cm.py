"""Exact proof of the Ramanujan relation A + B e_z = 0 (lem:ramrel) at the 13 (10,3,9) points.

For each z: tau_z is fixed by alpha = W_Q beta, beta of prime degree N in the Hecke double coset of Gamma_0(6).
With Psi_N(X,Y) = prod (Y - t(beta_i tau)) for the Hauptmodul t of X_0(6) and G = Psi_N(X, mu_Q(Y)),
the branch Y(X) = t(alpha tau) through (X0, X0), X0 = t(tau_z), gives
  e_z = r'(X0)/(r^2 s)(X0) + (Y''/Y')/((Y'-1) r s)(X0),   F = r(t) theta_q t,  s = sqrt P(x(t)),
computed exactly in Q(X0, sqrt D). Output: data/anomalous/g3_ramanujan_cm.json.  Pure Python + sympy + mpmath.
"""
import json, os
from fractions import Fraction as Fr
from math import comb, gcd
import sympy as sp
from sympy import isprime
from mpmath import mp, mpf, mpc, qp, exp, pi, sqrt as msqrt
mp.dps=60
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# ---- 1. Hecke modular polynomial of degree N for t
def mul(a,b,P):
    r=[0]*P
    for i,x in enumerate(a):
        if x==0 or i>=P: continue
        for j in range(min(len(b),P-i)):
            if b[j]: r[i+j]+=x*b[j]
    return r
def euler(P, d, e):          # prod (1-q^{dn})^e to precision P
    s=[0]*P; s[0]=1
    for n in range(1,P):
        if d*n>=P: break
        # multiply by (1-q^{dn})^e via repeated factor
        for _ in range(abs(e)):
            if e>0:
                for k in range(P-1,d*n-1,-1): s[k]-=s[k-d*n]
            else:
                for k in range(d*n,P): s[k]+=s[k-d*n]
    return s
def tser(P):
    s=[0]*P; s[0]=1
    for d,e in ((1,4),(6,8),(2,-8),(3,-4)):
        s=mul(s,euler(P,d,e),P)
    return [0]+s[:P-1]          # t = q*(...)
def modpoly(N, extra=12):
    P=N+2+extra; L=N*P
    t=tser(L)
    tk=[1]+[0]*(L-1); tN=[0]*P
    for i in range(P):
        if N*i<L: tN[i]=t[i] if False else 0
    tN=[0]*P
    for i in range(L):
        if t[i] and N*i<P: tN[N*i]=t[i]
    tNk=[1]+[0]*(P-1)
    p=[None]
    for k in range(1,N+2):
        tk=mul(tk,t,L); tNk=mul(tNk,tN,P)
        p.append([tNk[n]+N*(tk[N*n] if N*n<L else None) for n in range(P)])
    e=[[1]+[0]*(P-1)]
    for k in range(1,N+2):
        acc=[0]*P
        for i in range(1,k+1):
            sgn=1 if i%2 else -1
            pr=mul(e[k-i],p[i],P)
            for n in range(P): acc[n]+=sgn*pr[n]
        assert all(a%k==0 for a in acc)
        e.append([a//k for a in acc])
    # express e_k as polynomials in t (triangular), check extra coefficients vanish
    tp=[[1]+[0]*(P-1)]
    for j in range(1,P): tp.append(mul(tp[-1],t[:P],P))
    polys=[]
    for k in range(N+2):
        r=e[k][:]; c=[0]*(P)
        for j in range(P):
            c[j]=r[j]
            if c[j]:
                for n in range(j,P): r[n]-=c[j]*tp[j][n]
        assert all(x==0 for x in c[N+2:]), (N,k,'degree too big')
        polys.append(c[:N+2])
    return polys   # Psi = sum_k (-1)^k e_k(X) Y^(N+1-k)

# ---- 2. a matrix alpha = W_Q beta fixing tau_z
d=json.load(open(ROOT+'/data/anomalous/g3_sp_gaps.json'))
W={1:[[1,0],[0,1]],2:[[2,-1],[6,-2]],3:[[3,1],[6,3]],6:[[0,-1],[6,0]]}
def adj(m): return [[m[1][1],-m[0][1]],[-m[1][0],m[0][0]]]
def mmul(a,b): return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
out=[]
for r in d['ramanujan_relation']:
    z=r['z']; y=float(r['y_z']); re=Fr(0) if r['q_sign']==1 else Fr(1,2)
    y2=Fr(y*y).limit_denominator(2000)
    # tau=re+iy: |tau|^2 = re^2+y2, 2re ; A tau^2 + B tau + C = 0 with A=1,B=-2re,C=re^2+y2
    A,B,C=Fr(1),-2*re,re*re+y2
    den=1
    for q in (A,B,C): den=den*q.denominator//gcd(den,q.denominator)
    A,B,C=int(A*den),int(B*den),int(C*den); g=gcd(gcd(A,B),C); A,B,C=A//g,B//g,C//g
    D=B*B-4*A*C
    best=None
    for v in range(1,40):
        for a in range(-400,401):
            al=[[a,-C*v],[A*v,a+B*v]]
            if gcd(gcd(al[0][0],al[0][1]),gcd(al[1][0],al[1][1]))!=1: continue
            for Q,w in W.items():
                b=mmul(adj(w),al)
                if any(x%Q for row in b for x in row): continue
                b=[[x//Q for x in row] for row in b]
                N=b[0][0]*b[1][1]-b[0][1]*b[1][0]
                if N<5 or N%2==0 or N%3==0 or not isprime(N): continue
                if b[1][0]%6: continue
                if best is None or N<best[0]: best=(N,Q,al,b)
    out.append(dict(z=z,tau=(A,B,C),D=D,N=best[0],Q=best[1],alpha=best[2],beta=best[3]))
    #print(z,(A,B,C),'D=',D,'N=',best[0],'Q=',best[1],'alpha=',best[2])
A_=out

# ---- 3. exact evaluation of e_z
PSI={}
for NN in sorted({o['N'] for o in A_}): PSI[NN]=modpoly(NN)
SER={r['z']:(r['A'],r['B']) for r in json.load(open(ROOT+'/data/anomalous/g3_sp_gaps.json'))['ramanujan_relation']}
MU={1:(1,0,0,1),2:(-1,1,-9,1),3:(0,1,9,0),6:(-9,1,-9,9)}   # t(W_Q tau)=(a t+b)/(c t+d)
T=sp.symbols('T')
xt=T*(1-10*T+9*T**2)/(1-9*T**2)**2
Pt=sp.together(1-40*xt+144*xt**2)
s_t=(9*T**2-18*T+1)*(9*T**2-2*T+1)/(1-9*T**2)**2
assert sp.simplify(s_t**2-Pt)==0 and s_t.subs(T,0)==1
r_t=sp.factor(sp.diff(xt,T)/(xt*s_t)); rp_t=sp.factor(sp.diff(r_t,T))
def tnum(tau):
    q=exp(2j*pi*tau); return q*qp(q)**4*qp(q**6)**8/(qp(q**2)**8*qp(q**3)**4)
class K:      # Q[T]/(m), m monic
    def __init__(s,m): s.m=m; s.n=len(m)-1
    def red(s,a):
        a=list(a)+[]
        while len(a)>s.n:
            c=a.pop()
            if c:
                for i in range(s.n): a[len(a)-s.n+i]-=c*s.m[i]
        return a+[Fr(0)]*(s.n-len(a))
    def mul(s,a,b):
        r=[Fr(0)]*(2*s.n-1)
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b): r[i+j]+=x*y
        return s.red(r)
    def add(s,a,b): return [x+y for x,y in zip(a,b)]
    def sc(s,c,a): return [c*x for x in a]
    def inv(s,a):
        aa=sp.Poly(list(reversed(a)),T,domain='QQ'); mm=sp.Poly(list(reversed(s.m)),T,domain='QQ')
        g,_,= sp.invert(aa.as_expr(),mm.as_expr()),None
        p=sp.Poly(g,T,domain='QQ').all_coeffs()[::-1]
        return s.red([Fr(int(sp.fraction(c)[0]),int(sp.fraction(c)[1])) for c in p])
    def const(s,c): return [Fr(c)]+[Fr(0)]*(s.n-1)
    def ev(s,expr,X):   # evaluate rational function in T at element X
        n,d=sp.fraction(sp.together(expr))
        def evp(p):
            co=sp.Poly(p,T,domain='QQ').all_coeffs(); acc=s.const(0)
            for c in co: acc=s.add(s.mul(acc,X),s.const(Fr(int(sp.fraction(c)[0]),int(sp.fraction(c)[1]))))
            return acc
        return s.mul(evp(n),s.inv(evp(d)))
    def iszero(s,a): return all(x==0 for x in a)
# L = K(w), w^2 = D : pairs
def lmul(k,D,a,b): return (k.add(k.mul(a[0],b[0]),k.sc(D,k.mul(a[1],b[1]))), k.add(k.mul(a[0],b[1]),k.mul(a[1],b[0])))
def ladd(k,a,b): return (k.add(a[0],b[0]),k.add(a[1],b[1]))
def linv(k,D,a):
    nrm=k.add(k.mul(a[0],a[0]),k.sc(-D,k.mul(a[1],a[1]))); ni=k.inv(nrm)
    return (k.mul(a[0],ni),k.sc(-1,k.mul(a[1],ni)))
def lnum(k,a,X0n,sD): # numeric value
    f=lambda v: sum(mpf(c.numerator)/c.denominator*X0n**i for i,c in enumerate(v))
    return f(a[0])+f(a[1])*sD
results=[]
for row in A_:
    z=Fr(row['z']); N=row['N']; Q=row['Q']; (A1,B1,C1)=row['tau']; D=row['D']; al=row['alpha']
    A,B=SER[row['z']]
    # tau0 and numeric X0
    tau0=(-B1+msqrt(mpf(D)))/(2*A1); tau0=mpc(mp.re(tau0),abs(mp.im(tau0)))
    X0n=tnum(tau0)
    quart=sp.Poly(sp.expand(T*(1-10*T+9*T**2)-sp.Rational(z.numerator,z.denominator)*(1-9*T**2)**2),T)
    fac=[f for f,_ in sp.factor_list(quart)[1]]
    best=min(fac,key=lambda f: abs(complex(f.as_expr().subs(T,sp.Float(str(mp.re(X0n)),50)))) )
    assert abs(mp.im(X0n))<mpf(10)**-40
    X0n=mp.re(X0n)
    mono=sp.Poly(best,T).monic(); m=[Fr(int(sp.fraction(c)[0]),int(sp.fraction(c)[1])) for c in reversed(mono.all_coeffs())]
    assert abs(sum(mpf(c.numerator)/c.denominator*X0n**i for i,c in enumerate(m)))<mpf(10)**-40
    k=K(m); X0=k.red([Fr(0),Fr(1)])
    # G(X,Y) = (cY+d)^(N+1) Psi(X, mu(Y)),  mu=mu_Q involution
    a_,b_,c_,d_=MU[Q]; Y=sp.symbols('Y'); Xs=sp.symbols('X')
    e=PSI[N]
    Psi=sum((-1)**kk*sum(sp.Integer(e[kk][j])*Xs**j for j in range(len(e[kk])))*((a_*Y+b_)**(N+1-kk))*((c_*Y+d_)**kk) for kk in range(N+2))
    G=sp.Poly(sp.expand(Psi),Xs,Y)
    gc=G.as_dict()
    pw=[k.const(1)]
    for i in range(2*N+6): pw.append(k.mul(pw[-1],X0))
    tay={}
    for i in range(4):
        for j in range(4-i):
            acc=k.const(0)
            for (aa,bb),cf in gc.items():
                if aa>=i and bb>=j:
                    acc=k.add(acc,k.sc(Fr(int(cf))*comb(aa,i)*comb(bb,j),pw[aa-i+bb-j]))
            tay[(i,j)]=acc
    assert k.iszero(tay[(0,0)]), 'point not on curve'
    node = k.iszero(tay[(1,0)]) and k.iszero(tay[(0,1)])
    # lambda = c tau0 + d in Q(sqrt D): tau0 = (-B1 + w)/(2A1)
    c,d=al[1][0],al[1][1]
    lam=(k.const(Fr(-c*B1,2*A1)+d),k.const(Fr(c,2*A1))); lamb=(lam[0],k.sc(-1,lam[1]))
    m1=lmul(k,D,lamb,linv(k,D,lam))
    L=lambda v:(v,k.const(0))
    if node:
        Q2=ladd(k,ladd(k,L(tay[(2,0)]),lmul(k,D,L(tay[(1,1)]),m1)),lmul(k,D,L(tay[(0,2)]),lmul(k,D,m1,m1)))
        assert k.iszero(Q2[0]) and k.iszero(Q2[1]), 'tangent cone'
        m1sq=lmul(k,D,m1,m1)
        Q3=ladd(k,ladd(k,L(tay[(3,0)]),lmul(k,D,L(tay[(2,1)]),m1)),ladd(k,lmul(k,D,L(tay[(1,2)]),m1sq),lmul(k,D,L(tay[(0,3)]),lmul(k,D,m1sq,m1))))
        den_=ladd(k,L(tay[(1,1)]),lmul(k,D,L(k.sc(2,tay[(0,2)])),m1))
        kk_=lmul(k,D,Q3,linv(k,D,den_)); kk_=(k.sc(-1,kk_[0]),k.sc(-1,kk_[1]))
        Ypp=(k.sc(2,kk_[0]),k.sc(2,kk_[1]))
    else:
        ms=k.sc(-1,k.mul(tay[(1,0)],k.inv(tay[(0,1)])))
        assert k.iszero(m1[1]) and k.iszero(k.add(m1[0],k.sc(-1,ms))), 'smooth slope'
        q2=k.add(k.add(k.sc(2,tay[(2,0)]),k.sc(2,k.mul(tay[(1,1)],ms))),k.sc(2,k.mul(tay[(0,2)],k.mul(ms,ms))))
        Ypp=L(k.sc(-1,k.mul(q2,k.inv(tay[(0,1)]))))
    r0=k.ev(r_t,X0); rp0=k.ev(rp_t,X0); s0=k.ev(s_t,X0)
    rs=k.mul(r0,s0); term1=k.mul(rp0,k.inv(k.mul(r0,rs)))
    lfac=lmul(k,D,lam,linv(k,D,ladd(k,lamb,(k.sc(-1,lam[0]),k.sc(-1,lam[1])))))
    term2=lmul(k,D,lfac,lmul(k,D,Ypp,linv(k,D,lmul(k,D,m1,L(rs)))))
    ez=ladd(k,L(term1),term2)
    rel=ladd(k,L(k.const(A)),(k.sc(B,ez[0]),k.sc(B,ez[1])))
    ok=k.iszero(rel[0]) and k.iszero(rel[1])
    s0n=sum(mpf(cc.numerator)/cc.denominator*X0n**i for i,cc in enumerate(s0))
    ezn=lnum(k,ez,X0n,msqrt(mpf(D)))
    print(row['z'],'N=',N,'Q=',Q,'deg K=',k.n,'node',node,'A+Be=0 exactly:',ok,'e_z num',mp.nstr(ezn,20),'-A/B',mp.nstr(mpf(-A)/B,20),'s(X0)',mp.nstr(s0n,8),'P(z)',float(1-40*z+144*z*z),flush=True)
    # rigour: t(tau0)=X0 exactly, via g(X)=G(X,X)=m^e h with h(X0)!=0 and the other roots of m far from X0
    gX=sp.Poly(G.as_expr().subs(Y,Xs),Xs,domain='QQ'); mp_=sp.Poly(mono.as_expr().subs(T,Xs),Xs,domain='QQ'); e_=0
    while True:
        qq,rr=sp.div(gX,mp_)
        if not rr.is_zero: break
        gX=qq; e_+=1
    hc=[mpf(int(sp.fraction(c)[0]))/int(sp.fraction(c)[1]) for c in gX.all_coeffs()]
    hval=abs(mp.polyval(hc,X0n)); hder=abs(mp.polyval([c*(len(hc)-1-i) for i,c in enumerate(hc[:-1])],X0n))+1
    others=[abs(complex(rt)-complex(X0n)) for rt in sp.Poly(mono.as_expr(),T).nroots(n=30)]
    sep=sorted(others)[1] if len(others)>1 else 1.0
    tdist=abs(tnum(tau0)-X0n); tder=abs(mp.diff(tnum,tau0))
    rig = e_>=1 and hval>1e-30 and hval>hder*1e-35 and sep>1e-6 and tdist<1e-40 and tder>1e-10
    print('   rigour: m^%d | G(X,X), |h(X0)|=%s, conj sep=%.2e, |t(tau0)-X0|=%s, |t\'(tau0)|=%s -> %s'%(e_,mp.nstr(hval,3),sep,mp.nstr(tdist,3),mp.nstr(tder,3),rig),flush=True)
    results.append(dict(z=row['z'],N=N,Q=Q,D=D,tau=row['tau'],alpha=al,deg_field=k.n,node=node,exact=ok,s_positive=bool(s0n>0),rigour=bool(rig),h_at_X0=mp.nstr(hval,5),e_z=mp.nstr(mp.re(ezn),25),A=A,B=B))
json.dump(results,open(ROOT+'/data/anomalous/g3_ramanujan_cm.json','w'),indent=1)
