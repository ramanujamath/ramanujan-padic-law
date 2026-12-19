"""Numerical identification of the two half-range sums in congruence (C) of rem:p3L8(10).
With h=(p-1)/2, A3=sum_{r<=h}(-1)^r H_r/r^2, A4=sum_{r<=h}(-1)^r H_{2r}/r^2, chi=chi_{-4}(p), q=q_p(2), B=B_{p-3},
E=E_{p-3} and L = (Li3((1+i)/2)+Li3((1-i)/2))/2 with Li3(z)=sum_{k<p} z^k/k^3 computed in F_p[i]:
  A3 == 65/24 B - 4 chi E q + 2/3 q^3 - 32 L,   A4 == 29/24 B - chi E q + 1/6 q^3 - 8 L   (mod p),
so 4A4 - A3 == 17/8 B.  Also checks the two-variable duality at w=-1 (as polynomials in x mod p):
  sum_{0<j<k<p} x^k (-1)^j/(jk) == Li2(1-x) - 2Li2((1-x)/2) + 2q Li1(-x) - 4q Li1((1+x)/2) + c_p,
  c_p = 2Li2(1/2) + 4q Li1(1/2) (value at x=0).   Run: python3 -I scripts/l8_Kp_C_trilog.py [PMAX]"""
import sys, sympy as sp
PMAX=int(sys.argv[1]) if len(sys.argv)>1 else 400
def gm(a,b,p): return ((a[0]*b[0]-a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p)
ok3=ok4=okd=n=0
for p in sp.primerange(11,PMAX):
    n+=1; h=(p-1)//2; inv=[0]+[pow(k,-1,p) for k in range(1,p)]
    H=[0]
    for k in range(1,p): H.append((H[-1]+inv[k])%p)
    A3=sum((-1)**r*H[r]*inv[r]**2 for r in range(1,h+1))%p
    A4=sum((-1)**r*H[2*r]*inv[r]**2 for r in range(1,h+1))%p
    Bq=sp.bernoulli(p-3); B=int(Bq.p)*pow(int(Bq.q),-1,p)%p
    chi=1 if p%4==1 else -1; E=int(sp.euler(p-3))%p; q=((pow(2,p-1,p*p)-1)//p)%p
    i2=inv[2]; L=[0,0]
    for z in [(i2,i2),(i2,p-i2)]:
        zk=(1,0)
        for k in range(1,p):
            zk=gm(zk,z,p); c=pow(inv[k],3,p); L=[(L[0]+zk[0]*c)%p,(L[1]+zk[1]*c)%p]
    assert L[1]==0; L=L[0]*i2%p
    f=lambda a,b: a*pow(b,-1,p)%p
    ok3+= A3==(f(65,24)*B-4*chi*E*q+f(2,3)*q**3-32*L)%p
    ok4+= A4==(f(29,24)*B-chi*E*q+f(1,6)*q**3-8*L)%p
    if p<200:
        # duality check as polynomials in x
        def comp(d,a,b):  # sum_k (a+bx)^k/k^d as coefficient list
            res=[0]*p; pw=[1]
            for k in range(1,p):
                new=[0]*(len(pw)+1)
                for t,cc in enumerate(pw):
                    new[t]=(new[t]+cc*a)%p; new[t+1]=(new[t+1]+cc*b)%p
                pw=new; c=pow(inv[k],d,p)
                for t,cc in enumerate(pw): res[t]=(res[t]+cc*c)%p
            return res
        Hb=[0]
        for k in range(1,p): Hb.append((Hb[-1]+(-1)**k*inv[k])%p)
        S=[0]*p
        for k in range(1,p): S[k]=Hb[k-1]*inv[k]%p
        R=[0]*p
        for coef,(d,a,b) in [(1,(2,1,p-1)),(-2,(2,i2,p-i2)),(2*q,(1,0,p-1)),(-4*q,(1,i2,i2))]:
            cc=comp(d,a,b)
            for t in range(p): R[t]=(R[t]+coef*cc[t])%p
        cp=(-R[0])%p; R[0]=0
        okd+= R==S
print('primes 11<=p<',PMAX,':',n,'  A3 formula:',ok3,'  A4 formula:',ok4,'  duality (p<200):',okd)
