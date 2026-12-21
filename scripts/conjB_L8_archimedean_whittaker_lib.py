# Local Whittaker functions W*_{t,v}(s, Char(L_v)) for the P1 cycle, v | 2, 3, by counting.
import numpy as np, itertools, sys
from fractions import Fraction as Fr
import os
PAIR=os.environ.get('PAIR','P1')
S1,S2,CC={'P1':(np.array([[0,6],[-4,0]]),np.array([[0,2],[-4,0]]),8),'R':(np.array([[1,2],[-2,-1]]),np.array([[2,2],[-4,-2]]),2),'R2':(np.array([[1,2],[-2,-1]]),np.array([[0,2],[-8,0]]),4)}[PAIR]
DQ=12*CC
def ordp(n,p):
    n=abs(int(n)); 
    if n==0: return 10**9
    k=0
    while n%p==0: n//=p; k+=1
    return k
def lattice_arrays(p,e):
    """coordinates y mod p^e of L_p; returns det and Bq(Jz,z) as int64 arrays"""
    R=np.arange(p**e,dtype=np.int64)
    x,y,u,v=np.meshgrid(R,R,R,R,indexing='ij')
    x=x.ravel(); y=y.ravel(); u=u.ravel(); v=v.ravel()
    c = 4*u if p==2 else u      # L_2 = [[x,y],[4u,v]], L_3 = M2(Z3)
    a,b,d=x,y,v
    det=a*d-b*c
    # Jz = S1 z S2
    z=[[a,b],[c,d]]
    def mm(A,Z):
        return [[A[i][0]*Z[0][j]+A[i][1]*Z[1][j] for j in range(2)] for i in range(2)]
    def mm2(Z,A):
        return [[Z[i][0]*A[0][j]+Z[i][1]*A[1][j] for j in range(2)] for i in range(2)]
    Jz=mm2(mm(S1.tolist(),z),S2.tolist())
    s=[[Jz[i][j]+z[i][j] for j in range(2)] for i in range(2)]
    dJ=Jz[0][0]*Jz[1][1]-Jz[0][1]*Jz[1][0]
    ds=s[0][0]*s[1][1]-s[0][1]*s[1][0]
    Bq=ds-dJ-det
    return det,Bq
# Q_alpha(z) = det/2 + sqrt3 * Bq/(12*CC) = det/2 + sqrt3*Bq/96
class Local:
    def __init__(s,p,e):
        s.p=p; s.e=e
        s.det,s.Bq=lattice_arrays(p,e)
        s.n=len(s.det)
        s.volL = Fr(1,4) if p==2 else Fr(1)
        s.dord = 2 if p==2 else 1          # ord_p(different of F) at the prime above p
    def ords(s,t0,t1):
        """ord_P(Q(y)-t) for t = t0 + t1 sqrt3 (Fractions); via norm. Returns array (capped)."""
        # Q - t = (det/2 - t0) + sqrt3 (Bq/96 - t1); scale by M
        M = DQ*t0.denominator*t1.denominator
        A = (s.det*(M//2) - (t0*M).numerator//(t0*M).denominator*1)  # exact since M divisible
        A = s.det*(M//2) - int(t0*M)
        B = s.Bq*(M//DQ) - int(t1*M)
        if s.p==2:
            N = (A*A - 3*B*B).astype(np.uint64)   # wraps mod 2^64: trailing zeros give ord_2 up to 63
            o = np.full(N.shape, 63, dtype=np.int64)
            nz = N!=0
            low = N[nz] & (~N[nz] + np.uint64(1))
            o[nz] = np.log2(low.astype(np.float64)).astype(np.int64)
        else:
            m=3**13
            A%=m; B%=m
            N=(A*A - 3*B*B) % m
            o=np.full(N.shape,13,dtype=np.int64); cur=N.copy(); o[:]=0
            alive=cur!=0
            o[~alive]=13
            for k in range(13):
                div = alive & (cur%3==0)
                o[div]+=1; cur[div]//=3
                alive = div
        return o - 2*ordp(M,s.p)
def whittaker_coeffs(loc,t0,t1,K):
    """W_t(s) = sum_k c_k q^{-ks}; returns list c_k (Fractions), q = p, using I_k = vol(P^{-k}) vol{Q-t in P^k d^{-1}}"""
    p=loc.p
    o=loc.ords(t0,t1)
    volO = Fr(1,2) if p==2 else None
    # vol(P^{-k}) = volO * p^k ; volO = |D_F|_p^{1/2}: p=2: 1/2 ; p=3: 3^{-1/2} (kept symbolic: factor sqrt3^{-1})
    I=[]
    for k in range(K+1):
        cnt=int(np.sum(o >= k - loc.dord))
        volk = loc.volL*Fr(cnt, loc.n)
        I.append(Fr(p)**k * volk)       # times volO (applied later)
    c=[I[0]]+[I[k]-I[k-1] for k in range(1,K+1)]
    return c, o
if __name__=='__main__':
    L2=Local(2,int(sys.argv[1]) if len(sys.argv)>1 else 4)
    c,o=whittaker_coeffs(L2,Fr(1,2),Fr(0),12)
    print([str(x) for x in c])
def stab_test():
    import random
    for e in (3,4,5):
        L2=Local(2,e)
        for (t0,t1) in [(Fr(1,2),Fr(0)),(Fr(1,2),Fr(1,8)),(Fr(1,2),Fr(-1,16)),(Fr(1,2),Fr(5,48))]:
            c,_=whittaker_coeffs(L2,t0,t1,14)
            print(e,t0,t1,[str(x) for x in c])
