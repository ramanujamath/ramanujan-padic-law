"""(17,6,72), thm:f72DLred: exact block identity for the twisted transform of lem:f72twist at n=mp, and the\nformula (*) modulo p^4 with the truncated sums a_0,a_1,a_2,b_KK,b_aK,b_aa,s (here A0,A1,A2,BKK,BaK,Baa,sig), exact rationals."""
from base import *
import sys
a,b,c=17,6,72
def vp(x,p):
    if x==0: return 99
    n,d=x.numerator,x.denominator;e=0
    while n%p==0:n//=p;e+=1
    while d%p==0:d//=p;e-=1
    return e
def vpP(P,p): return min(vp(x,p) for x in P)
def hom(j0,p,R,init):
    """signed 6A recurrence with parameter w=p(j0+v): y_r for r=0..R-1, init=(y_0,y_{-1})"""
    y=[init[0]]; ym1=init[1]
    for r_ in range(1,R):
        x=lin(r_+p*j0,p); x1=lin(r_-1+p*j0,p)
        t=sc(7,mul(x,x1)); t[0]+=2
        prev2=y[r_-2] if r_>=2 else ym1
        val=add(sc(-1,mul(t,y[r_-1])),sc(8,mul(mul(x1,x1),prev2)))
        y.append(mul(val,inv(mul(x,x))))
    return y
def er(aa,j0,p,r_):
    P=ONE
    for s_ in range(1,r_): P=mul(P,lin(1-Fr(aa*p,s_),0))
    D=ONE
    for t_ in range(1,r_+1): D=mul(D,lin(1+Fr(p*j0,t_),Fr(p,t_)))
    return mul(P,inv(D))
"""Round 2: block expansion of the twisted transform modulo p^4.  Everything as integers mod p^4 (series in v mod v^4)."""
from base import *
import itertools
a_,b_,c_=17,6,72
def modp(x,P): return x.numerator*pow(x.denominator,-1,P)%P
def Fmod(P_,PP): return [modp(x,PP) for x in P_]
def phis(p,R=None):
    """Taylor coefficients phi_i[r], i<=2, of the signed 6A solution rho^pm_r(w), and S_r(w)/w^2 at w=0, r<p (exact)"""
    R=R or p
    # power series in w: use base with s=1 at j0=0: lin(r,1) means r+w
    y=[ONE]; ym1=[Fr(0)]*K
    S=[[Fr(0)]*K]; Sm1=ONE
    for r_ in range(1,R):
        x=lin(r_,1); x1=lin(r_-1,1)
        t=sc(7,mul(x,x1)); t[0]+=2
        def step(arr,prev2):
            val=add(sc(-1,mul(t,arr[r_-1])),sc(8,mul(mul(x1,x1),prev2)))
            return mul(val,inv(mul(x,x)))
        y.append(step(y,y[r_-2] if r_>=2 else ym1))
        S.append(step(S,S[r_-2] if r_>=2 else Sm1))
    return y,S
def sums(p):
    PP=p**4
    y,S=phis(p)
    H=[Fr(0)];H2=[Fr(0)]
    for i in range(1,p): H.append(H[-1]+Fr(1,i)); H2.append(H2[-1]+Fr(1,i*i))
    A0=A1=A2=BKK=BaK=Baa=sig=Fr(0)
    for r in range(1,p):
        cr=Fr((-1)**(r-1),r*8**r)
        f0,f1,f2=y[r][0],y[r][1],y[r][2]
        Hr,Hp,H2r,H2p=H[r],H[r-1],H2[r],H2[r-1]
        A0+=cr*f0; A1+=cr*(f1-f0*Hr); A2+=-cr*f0*Hp
        BKK+=cr*(f2-f1*Hr+f0*(Hr*Hr/2+H2r/2)); BaK+=cr*(-f1*Hp+f0*Hp*Hr); Baa+=cr*f0*(Hp*Hp/2-H2p/2)
        sig+=cr*S[r][2]
    q=Fr(8**(p-1)-1,p)
    return dict(A0=A0,A1=A1,A2=A2,BKK=BKK,BaK=BaK,Baa=Baa,sig=sig,q=q)
def Wser(p,s,aa,j):
    """W(a,K) = (1+pq)^a Phi(a,K) with K=j+v as a series in v (Fractions)"""
    Kv=lin(j,1); a=Fr(aa)
    inner=add(add(lin(s['A0'],0),sc(p,add(sc(s['A1'],Kv),lin(s['A2']*a,0)))),
              sc(p*p,add(add(sc(s['BKK'],mul(Kv,Kv)),sc(s['BaK']*a,Kv)),lin(s['Baa']*a*a,0))))
    Phi=add(ONE,sc(a*p,inner))
    from math import comb
    pw=lin(sum(comb(aa,i)*(p*s['q'])**i for i in range(4)),0)
    return mul(pw,Phi)

if __name__=='__main__':
    import sys
    for p,M in ((11,4),(13,3),(17,2)):
        s=sums(p); G=Gseq(M*p+1,p); r=rseq(a_,b_,c_,M*p+1,p)
        for m in range(1,M+1):
            lhs=mul(r[m*p],inv(beta(m*p,p)))
            exact=[Fr(0)]*K; approx=[Fr(0)]*K
            for j in range(m+1):
                aa=m-j
                ker=binomv(m*p,j*p,p)
                bA=G[j*p]
                if aa>0:
                    for r_ in range(1,p):
                        bA=add(bA,mul(sc(aa*p*Fr((-1)**(r_-1),r_*8**r_),er(aa,j,p,r_)),G[j*p+r_]))
                exact=add(exact,mul(sc(Fr(8)**(aa*p),ker),bA))
                W=Wser(p,s,aa,j) if aa>0 else ONE
                blk=mul(G[j*p],W)
                if aa>0 and j>=1:
                    Kv=lin(j,1); blk=add(blk,mul(G[j*p-1],sc(aa*p**3*s['sig'],mul(Kv,Kv))))
                approx=add(approx,mul(sc(Fr(8)**aa,ker),blk))
            print('p=%d m=%d  exact block identity: %s   truncated formula (*): v_p(error) = %d'%(p,m,exact==lhs,vpP(add(approx,sc(-1,lhs)),p)))
