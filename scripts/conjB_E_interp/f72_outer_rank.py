import random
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
NM=16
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
random.seed(3)
npts=26
pts=[tuple(random.randint(1,10**9) for _ in range(3)) for _ in range(npts)]
fams=[Tfam(*q) for q in pts]
rows=[[ (F[n][d]-rF[n][d])%P for F in fams]+[0] for n in range(1,NM+1) for d in (1,2,3)]
rows.append([1]*npts+[1])
def rank(M):
    M=[r[:] for r in M]; rk=0; cols=len(M[0])
    for c in range(cols):
        piv=next((i for i in range(rk,len(M)) if M[i][c]),None)
        if piv is None: continue
        M[rk],M[piv]=M[piv],M[rk]; iv=pow(M[rk][c],P-2,P)
        M[rk]=[x*iv%P for x in M[rk]]
        for i in range(len(M)):
            if i!=rk and M[i][c]:
                f=M[i][c]; M[i]=[(x-f*y)%P for x,y in zip(M[i],M[rk])]
        rk+=1
    return rk
A=[r[:-1] for r in rows]
print('rank A',rank(A),'rank [A|b]',rank(rows),'(20 moments)')
# also with eta tied to 1-lam (lam, lp) and with lp=lam (lam,eta)
