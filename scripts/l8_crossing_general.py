"""L8: T^(lam)_{mp}(pv) modulo (p^4, v^3) in closed form, for all 1 <= m < p (rem:p3L8(11)).
Claim, with t_lam(n,k) the summand of T^(lam)_n (Lemma lem:interpL8), h = (p-1)/2,
  nu_lam(m,j) = S(m,v)+S(2j,2lam v)+S(2m-2j,(2-2lam)v)-3S(j,lam v)-3S(m-j,(1-lam)v)   (Lemma lem:defjac4),
  base_r = (p-1)!^2 (2r-p)! (2p-2r)! / (r!^3 (p-r)!^3)   for h < r < p,
  kappa = sum_{h<r<p} base_r (mod p^2),  X1..X4 = sum_{h<r<p} base_r * (H_{2r-p}, H_r, H_{2p-2r}, H_{p-r})  (mod p),
  Sig_lam(j) = kappa + p[(2j+1+2lam v)X1 - 3(j+lam v)X2 + (2(m-1-j)+(2-2lam)v)X3 - 3(m-1-j+(1-lam)v)X4]:
  T^(lam)_{mp}(pv) == sum_{j<=m} t_lam(m,j)(1 - p^3 B nu_lam(m,j)/3)
        + p^2 (m+v) sum_{j<m} t_lam(m-1,j) [ (2j+1+2lam v) Sig_lam(j) + (2(m-1-j)+1+2(1-lam)v) Sig_{1-lam}(m-1-j) ]
  modulo (p^4, v^3).  Checked exactly against direct computation.  Run: python3 -I scripts/l8_crossing_general.py [PMAX] [MMAX]"""
import sys, sympy as sp
from fractions import Fraction as Fr
from math import factorial as fa
D=3
def T(*c): return tuple([Fr(x) for x in c]+[Fr(0)]*(D-len(c)))
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def mul(a,b): return tuple(sum(a[i]*b[k-i] for i in range(k+1)) for k in range(D))
def inv(a):
    b=[1/a[0]]+[Fr(0)]*(D-1)
    for k in range(1,D): b[k]=-sum(a[i]*b[k-i] for i in range(1,k+1))/a[0]
    return tuple(b)
def sc(a,k): return tuple(x*k for x in a)
def lin(c0,c1): return T(c0,c1)
def G(cc,n,s=1):
    r=T(1)
    for i in range(1,n+1): r=mul(r,lin(i,cc*s))
    return r
def tl(lam,n,k,s=1):
    num=mul(mul(G(1,n,s),G(2*lam,2*k,s)),G(2-2*lam,2*n-2*k,s))
    den=mul(mul(G(lam,k,s),G(1-lam,n-k,s)),mul(mul(G(lam,k,s),G(lam,k,s)),mul(G(1-lam,n-k,s),G(1-lam,n-k,s))))
    return mul(num,inv(den))
def S(M,w0,w1):
    r=T(0)
    for b in range(M):
        x=lin(b+w0,w1); r=add(r,mul(x,add(x,T(1))))
    return r
def red(x,M):
    out=[]
    for q in x:
        q=Fr(q); assert q.denominator%M and True
        out.append(q.numerator*pow(q.denominator,-1,M)%M)
    return out
def Hn(n): return sum(Fr(1,i) for i in range(1,n+1))
PMAX=int(sys.argv[1]) if len(sys.argv)>1 else 24
MMAX=int(sys.argv[2]) if len(sys.argv)>2 else 4
ok=tot=0
for p in sp.primerange(11,PMAX):
    h=(p-1)//2; p4=p**4
    Bq=sp.bernoulli(p-3); B=Fr(int(Bq.p),int(Bq.q))
    base={r:Fr(fa(p-1)**2*fa(2*r-p)*fa(2*p-2*r),fa(r)**3*fa(p-r)**3) for r in range(h+1,p)}
    kap=sum(base.values())
    X=[sum(base[r]*Hn(f(r)) for r in base) for f in (lambda r:2*r-p,lambda r:r,lambda r:2*p-2*r,lambda r:p-r)]
    for m in range(1,min(MMAX,p-1)+1):
        for lam in (Fr(1,2),Fr(0)):
            exact=T(0)
            for k in range(m*p+1): exact=add(exact,tl(lam,m*p,k,p))
            def Sig(l,j):
                return add(T(kap),sc(add(add(sc(lin(2*j+1,2*l),X[0]),sc(lin(j,l),-3*X[1])),
                                     add(sc(lin(2*(m-1-j),2-2*l),X[2]),sc(lin(m-1-j,1-l),-3*X[3]))),p))
            pred=T(0)
            for j in range(m+1):
                nu=sub(add(add(S(m,0,1),S(2*j,0,2*lam)),S(2*m-2*j,0,2-2*lam)),add(sc(S(j,0,lam),3),sc(S(m-j,0,1-lam),3)))
                pred=add(pred,mul(tl(lam,m,j),sub(T(1),sc(nu,p**3*B/3))))
            for j in range(m):
                inner=add(mul(lin(2*j+1,2*lam),Sig(lam,j)),mul(lin(2*(m-1-j)+1,2*(1-lam)),Sig(1-lam,m-1-j)))
                pred=add(pred,sc(mul(mul(lin(m,1),tl(lam,m-1,j)),inner),p**2))
            good=red(sub(exact,pred),p4)==[0,0,0]; ok+=good; tot+=1
            if not good: print('FAIL p',p,'m',m,'lam',lam,red(sub(exact,pred),p4))
    print('p',p,'done',flush=True)
print('closed form for T^(lam)_{mp}(pv) mod (p^4,v^3):',ok,'of',tot)
