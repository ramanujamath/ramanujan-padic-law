"""(17,6,72): the decoupled outer deformations on the 8-side (inner 6A, Franel) and the 9-side (inner (10,3,9)) together:
sum_k Gamma_1(n)/(Gamma_lam(k)Gamma_eta(n-k)) lam0^{n-k} (-1)^k rho^{good}_k(kappa v), lam0 = 8, 9, all (lam,eta,kappa).
The affine span of both families (20 moments each) does not contain rho_n mod v^4 for n<=24 (mod 2^61-1).
(For n<=16 the system happens to be consistent, rank 33; it fails once n<=24 is imposed.)"""
P=(1<<61)-1
O=4
def mul(a,b):
    r=[0]*O
    for i in range(O):
        if a[i]:
            for j in range(O-i): r[i+j]=(r[i+j]+a[i]*b[j])%P
    return r
def inv(a):
    r=[0]*O; i0=pow(a[0],P-2,P); r[0]=i0
    for k in range(1,O): r[k]=(-sum(a[j]*r[k-j] for j in range(1,k+1))*i0)%P
    return r
def add(a,b): return [(x+y)%P for x,y in zip(a,b)]
def sc(a,s): return [(x*s)%P for x in a]
def lin(c0,c1): return [c0%P,c1%P,0,0]
def Gm(n,c):
    r=[1,0,0,0]
    for i in range(1,n+1): r=mul(r,lin(i,c))
    return r
def rhogen(Nmax,a,b,c,cc=1):
    r=[[1,0,0,0]]
    for n in range(1,Nmax+1):
        Nn=lin(n,cc); Nm=lin(n-1,cc)
        t=mul(add(sc(mul(Nn,Nn),a),add(sc(Nn,-a),lin(b,0))),r[n-1])
        if n>=2: t=add(t,sc(mul(mul(Nm,Nm),r[n-2]),-c))
        r.append(mul(t,inv(mul(Nn,Nn))))
    return r
NM=24
def Tfam(lam,eta,lp):
    g=rhogen(NM,7,2,-8,lp)
    out=[]
    for n in range(NM+1):
        s=[0]*O
        for k in range(n+1):
            s=add(s,sc(mul(mul(Gm(n,1),inv(mul(Gm(k,lam),Gm(n-k,eta)))),g[k]),pow(8,n-k,P)*(-1)**k))
        out.append(s)
    return out
rF=rhogen(NM,17,6,72)
def Tfam9(lam,eta,lp):
    g=rhogen(NM,10,3,9,lp)
    out=[]
    for n in range(NM+1):
        s=[0]*O
        for k in range(n+1):
            s=add(s,sc(mul(mul(Gm(n,1),inv(mul(Gm(k,lam),Gm(n-k,eta)))),g[k]),pow(9,n-k,P)*(-1)**k))
        out.append(s)
    return out
import random, itertools, sys
NM_=NM
mons=[(a,b,c) for a in range(4) for b in range(4) for c in range(4) if a+b+c<=3]
random.seed(11)
pts=[tuple(random.randint(1,10**6) for _ in range(3)) for _ in range(20)]
def solve(M,rhs):  # square mod P
    n=len(M); A=[M[i][:]+[rhs[i]] for i in range(n)]
    for c in range(n):
        piv=next(i for i in range(c,n) if A[i][c]); A[c],A[piv]=A[piv],A[c]
        iv=pow(A[c][c],P-2,P); A[c]=[x*iv%P for x in A[c]]
        for i in range(n):
            if i!=c and A[i][c]:
                f=A[i][c]; A[i]=[(x-f*y)%P for x,y in zip(A[i],A[c])]
    return [A[i][n] for i in range(n)]
V=[[pow(p[0],m[0],P)*pow(p[1],m[1],P)*pow(p[2],m[2],P)%P for m in mons] for p in pts]
def moments(fam):
    vals=[fam(*p) for p in pts]
    M={}
    for n in range(1,NM+1):
        for d in (1,2,3):
            M[(n,d)]=solve(V,[vals[i][n][d] for i in range(20)])
    return M
M8=moments(Tfam); M9=moments(Tfam9)
rFd={(n,d):rF[n][d] for n in range(1,NM+1) for d in (1,2,3)}
keys=sorted(rFd)
cols=[('8',m) for m in mons]+[('9',m) for m in mons]
def colvec(c):
    M=M8 if c[0]=='8' else M9
    i=mons.index(c[1])
    return [M[k][i] for k in keys]+[1 if c[1]==(0,0,0) else 0]
b=[rFd[k] for k in keys]+[1]
def solve_support(sup):
    A=[colvec(c) for c in sup]
    rows=len(b); n=len(sup)
    Mx=[[A[j][i] for j in range(n)]+[b[i]] for i in range(rows)]
    rk=0; piv=[]
    for c in range(n):
        p=next((i for i in range(rk,rows) if Mx[i][c]),None)
        if p is None: continue
        Mx[rk],Mx[p]=Mx[p],Mx[rk]; iv=pow(Mx[rk][c],P-2,P); Mx[rk]=[x*iv%P for x in Mx[rk]]
        for i in range(rows):
            if i!=rk and Mx[i][c]:
                f=Mx[i][c]; Mx[i]=[(x-f*y)%P for x,y in zip(Mx[i],Mx[rk])]
        piv.append(c); rk+=1
    if any(Mx[i][n] for i in range(rk,rows)): return None
    sol=[0]*n
    for r,c in enumerate(piv): sol[c]=Mx[r][n]
    return sol
full=solve_support(cols)
import os
res=f'8-side and 9-side decoupled transforms together, n<={NM}: rho in the affine span mod v^4: {full is not None}'
print(res)
open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data','anomalous','outside','conjB_f72_outer_rank89.txt'),'w').write(res+'\n')
