"""Taylor coefficients in w of the archimedean deformed companion law f(w) (truncated power series arithmetic)."""
import mpmath as mp, sys
from fractions import Fraction as Fr
sys.path.insert(0,'.')
from arch_dual import SER
M=int(sys.argv[3]) if len(sys.argv)>3 else 4
def smul(a,b): return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(M)]
def sinv(a):
    r=[1/a[0]]+[mp.mpf(0)]*(M-1)
    for k in range(1,M): r[k]=-sum(a[i]*r[k-i] for i in range(1,k+1))/a[0]
    return r
def ssub(a,b): return [x-y for x,y in zip(a,b)]
def poly(cs,k):  # polynomial in n=k+w given coefficients in n (list low->high) -> series
    # evaluate p(k+w) Taylor in w
    out=[mp.mpf(0)]*M
    from math import comb
    for d,c in enumerate(cs):
        for j in range(min(d,M-1)+1): out[j]+=c*comb(d,j)*mp.mpf(k)**(d-j)
    return out
Pc=[-8,40,-72,48]   # 2(2n-1)(12n^2-12n+4) = 48n^3-72n^2+40n-8
Qc=[-384,1408,-1536,512]  # 128(n-1)(2n-3)(2n-1)
def f(A,B,z,N):
    zz=mp.mpf(z.numerator)/z.denominator
    one=[mp.mpf(1)]+[mp.mpf(0)]*(M-1); zero=[mp.mpf(0)]*M
    s1=smul(ssub(one,smul([0,0,mp.mpf(4)]+[0]*(M-3),one)), sinv(poly([0,0,0,1],1)))
    r=[one, smul(poly(Pc,1),sinv(poly([0,0,0,1],1)))]; s=[zero,s1]
    for k in range(2,N):
        i3=sinv(poly([0,0,0,1],k)); P=poly(Pc,k); Q=poly(Qc,k)
        r.append(smul(i3,ssub(smul(P,r[-1]),smul(Q,r[-2]))))
        s.append(smul(i3,ssub(smul(P,s[-1]),smul(Q,s[-2]))))
    kap=smul(s[-1],sinv(r[-1]))
    tot=zero
    for n in range(N):
        c=[mp.mpf(A+B*n),mp.mpf(B)]+[mp.mpf(0)]*(M-2)
        t=smul(c,ssub(s[n],smul(kap,r[n])))
        tot=[a+b*zz**n for a,b in zip(tot,t)]
    return tot,kap
if __name__=='__main__':
    mp.mp.dps=int(sys.argv[2])
    A,B,z=SER[sys.argv[1]]
    tot,kap=f(A,B,z,int(mp.mp.dps*3.6)+60)
    for k in range(M): print(k, mp.nstr(tot[k],50), mp.nstr(kap[k],40))
