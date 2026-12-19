# fast mod-p evaluations at y in F_p
import random
def inv_table(p): 
    inv=[0]*p; inv[1]=1
    for k in range(2,p): inv[k]=(p-(p//k)*inv[p%k]%p)%p
    return inv
class FP:
    def __init__(s,p):
        s.p=p; s.inv=inv_table(p)
        s.ipow={d:[pow(s.inv[k],d,p) if k else 0 for k in range(p)] for d in (1,2,3)}
        H=[0]*p; Hb=[0]*p; H2=[0]*p
        for k in range(1,p):
            H[k]=(H[k-1]+s.inv[k])%p; Hb[k]=(Hb[k-1]+(-1)**k*s.inv[k])%p; H2[k]=(H2[k-1]+s.ipow[2][k])%p
        s.H=H; s.Hb=Hb; s.H2=H2
    def Li(s,d,y):
        p=s.p; y%=p; t=1; tot=0; ip=s.ipow[d]
        for k in range(1,p):
            t=t*y%p; tot+=t*ip[k]
        return tot%p
    def S(s,a,b,x,y):
        """sum_{0<j<k<p} x^k y^j /(k^a j^b)"""
        p=s.p; x%=p; y%=p; inner=0; yj=1; xk=1; tot=0
        ia=s.ipow[a]; ib=s.ipow[b]
        for k in range(1,p):
            xk=xk*x%p
            tot+=xk*ia[k]%p*inner
            yj=yj*y%p; inner=(inner+yj*ib[k])%p
        return tot%p
def solve_mod(rows,rhs,p):
    """least: gaussian elimination, return solution or None (inconsistent); free vars set 0; also return rank"""
    m=len(rows[0]); A=[r[:]+[b] for r,b in zip(rows,rhs)]; piv=[]; r=0
    for c in range(m):
        pr=None
        for i in range(r,len(A)):
            if A[i][c]%p: pr=i;break
        if pr is None: continue
        A[r],A[pr]=A[pr],A[r]; iv=pow(A[r][c],-1,p)
        A[r]=[x*iv%p for x in A[r]]
        for i in range(len(A)):
            if i!=r and A[i][c]%p:
                f=A[i][c]; A[i]=[(x-f*z)%p for x,z in zip(A[i],A[r])]
        piv.append(c); r+=1
    for i in range(r,len(A)):
        if A[i][m]%p: return None,piv
    sol=[0]*m
    for i,c in enumerate(piv): sol[c]=A[i][m]
    return sol,piv
def ratrec(a,p):
    # rational reconstruction
    import math
    r0,r1=p,a%p; s0,s1=0,1
    B=int(math.isqrt(p//2))
    while r1>B:
        q=r0//r1; r0,r1=r1,r0-q*r1; s0,s1=s1,s0-q*s1
    if s1==0 or abs(s1)>B: return None
    from fractions import Fraction
    return Fraction(r1,s1) if s1>0 else Fraction(-r1,-s1)
