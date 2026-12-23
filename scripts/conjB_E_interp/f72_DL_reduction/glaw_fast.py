"""(17,6,72), thm:f72DLred: the twisted law (G_p) of lem:f72twist for 1<=j<=min(p-1,12), checked in Z/p^E
(series in v mod v^4; each multiple of p costs two digits in the recurrence and one in binom(-pv,k), so E=3M+12 leaves 12)."""
import sys
import os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from f72_DL_fast import primes, bmod, mul, inv_unit, vp, shift
Kk=4
def G_seq(N,s,p,E):
    mod=p**E
    G=[[1,0,0,0]]; C=[1,0,0,0]   # C = binom(-s v, k)
    for k in range(1,N):
        num=mul(C,[(-(k-1))%mod,(-s)%mod,0,0],mod)
        if k%p==0 and s==p:
            assert all(t%p==0 for t in num); num=[t//p for t in num]; C=mul(num,[pow(k//p,-1,mod),0,0,0],mod)
        else:
            C=mul(num,[pow(k,-1,mod),0,0,0],mod)
        x=[k%mod,s,0,0]; x1=[(k-1)%mod,s,0,0]
        rhs=mul(mul([0,s,0,0],[0,s,0,0],mod),[c*pow(8,k,mod)%mod for c in C],mod)
        t=mul([7*k%mod,7*s%mod,0,0],x1,mod); t[0]=(t[0]+2)%mod
        val=[(rhs[i]-mul(t,G[k-1],mod)[i]+8*mul(mul(x1,x1,mod),G[k-2] if k>=2 else [0]*4,mod)[i])%mod for i in range(4)]
        if s==p and k%p==0:
            j=k//p
            assert all(t_%p**2==0 for t_ in val),(p,k)
            val=[t_//p**2 for t_ in val]; d=mul([j,1,0,0],[j,1,0,0],mod)
        else:
            d=mul(x,x,mod)
        G.append(mul(val,inv_unit(d,mod),mod))
    return G
def franel(n):
    from math import comb
    return [sum(comb(k,s)**3 for s in range(k+1)) for k in range(n)]
def check(p,M):
    E=3*M+4+8; mod=p**E; prec=E-3*M
    Gp=G_seq(M*p+1,p,p,E); G=G_seq(M+1,1,p,E)
    B=bmod(p); P4=p**4; f=franel(M+1)
    worst=99
    for j in range(1,M+1):
        Kv=[j,1,0,0]; K3=mul(mul(Kv,Kv,mod),Kv,mod)
        f1=[(-p**3*B*pow(3,-1,P4)*((K3[i]-(1 if i==3 else 0))))%mod+(1 if i==0 else 0) for i in range(4)]
        rhs=mul(f1,G[j],mod)
        rhs=[(rhs[i]-7*pow(6,-1,P4)*p**3*B*mul(K3,G[j-1],mod)[i])%mod for i in range(4)]
        rhs[3]=(rhs[3]-14*pow(9,-1,P4)*p**3*B*(((-1)**j*f[j])-(-8)**j))%mod
        d=[(x-y)%P4 for x,y in zip(Gp[j*p],rhs)]
        worst=min(worst,min(vp(x,p,4) for x in d))
    return worst
if __name__=='__main__':
    lo,hi=int(sys.argv[1]),int(sys.argv[2]); bad=0;n=0
    for p in primes(lo,hi):
        if p<11: continue
        M=min(p-1,12); w=check(p,M); n+=1
        if w<4: bad+=1; print('FAIL',p,w,flush=True)
    print('primes',n,'failures',bad)
