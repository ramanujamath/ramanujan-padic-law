"""rem:L8laws (4),(5) in sec/digits.tex (2026-12-19). L8 = C-family (12,4,32) at z=1/64, A=1, B=6.
 (4) combined law  T1 + p Y == -(1/2)(1-2p) q2~ - (p/2) chi_{-4}(p) L(3-p,chi_{-4})  (mod p^2), q2~ Fermat quotient mod p^2;
     block identity varsigma_k(p) = (s_p v_{p+k} - v_p s_{p+k}) / W_p  (exact).
 (5)(i)  s_n/v_n -> Catalan/4.
     (ii) no formula s_n = sum_i t(n,i) R(n,i), R in a 34-function space of weight <= 2 harmonic numbers (inconsistent mod a large prime, n<50).
     (iii) sum_{k<p} s_k x^k (mod p) not in the span of {F, thF, th^2F} x {1, Li1(f), Li2(f), Li1(f)Li1(g)}, f,g in {16x,32x,1-16x,1-32x} (p=211,223).
Usage: python3 conjB_companion_closedform.py"""
import sys, os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from math import comb, isqrt
import sympy, mpmath as mp
from conjB_companion_sums import parts, fq, F
from conjB_eis_series import Lval
a,b,c=12,4,32
def seq(y0,y1,N):
    y=[Fr(y0),Fr(y1)]
    for n in range(2,N):
        P=2*(2*n-1)*(a*(n-1)**2+a*(n-1)+b); Q=4*c*(n-1)*(2*n-3)*(2*n-1)
        y.append((P*y[n-1]-Q*y[n-2])/n**3)
    return y
def seqmod(y0,y1,p,N):
    y=[y0%p,y1%p]
    for n in range(2,N):
        P=2*(2*n-1)*(a*(n-1)**2+a*(n-1)+b); Q=4*c*(n-1)*(2*n-3)*(2*n-1)
        y.append((P*y[n-1]-Q*y[n-2])*pow(n**3,-1,p)%p)
    return y
def solve_mod(rows,rhs,P):
    m=len(rows); n=len(rows[0]); A=[[x%P for x in r]+[y%P] for r,y in zip(rows,rhs)]; r=0
    for col in range(n):
        pr=next((i for i in range(r,m) if A[i][col]),None)
        if pr is None: continue
        A[r],A[pr]=A[pr],A[r]; inv=pow(A[r][col],-1,P); A[r]=[x*inv%P for x in A[r]]
        for i in range(m):
            if i!=r and A[i][col]: f=A[i][col]; A[i]=[(x-f*y)%P for x,y in zip(A[i],A[r])]
        r+=1
    return r, all(A[i][n]==0 for i in range(r,m))
def fm(x,P): return x.numerator*pow(x.denominator,-1,P)%P
def check4():
    ok=n=0
    for p in sympy.primerange(11,300):
        T1,Y,_=parts(a,b,c,Fr(1,64),1,6,p); m2=p*p
        chi=int(sympy.kronecker_symbol(-4,p)); L=Lval(-4,p); q=fq(2,p)
        tgt=(-(1-2*p)*q*F(Fr(1,2),m2)-p*chi*L*F(Fr(1,2),m2))%m2
        n+=1; ok+=(T1+p*Y-tgt)%m2==0
    print('(4) combined law: %d/%d primes 11<=p<300'%(ok,n))
    for p in [11,13,17]:
        v=seq(1,8,2*p+2); s=seq(0,1,2*p+2); W=v[p-1]*s[p]-v[p]*s[p-1]; y=[Fr(1),Fr(0)]
        for k in range(1,p):
            nn=p+k; P_=2*(2*nn-1)*(a*(nn-1)**2+a*(nn-1)+b); Q=4*c*(nn-1)*(2*nn-3)*(2*nn-1)
            y.append((P_*y[-1]-Q*y[-2])/nn**3)
        print('(4) block identity p=%d:'%p, all(y[k+1]==(s[p]*v[p+k]-v[p]*s[p+k])/W for k in range(p)))
def check5():
    N=200; v=seq(1,8,N); s=seq(0,1,N); mp.mp.dps=40
    sig=mp.mpf(s[-1].numerator)/s[-1].denominator/(mp.mpf(v[-1].numerator)/v[-1].denominator)
    print('(5i) s_n/v_n - G/4 at n=199:', mp.nstr(sig-mp.catalan/4,5))
    N=50; v=seq(1,8,N); s=seq(0,1,N); H=[[Fr(0)]*(2*N+2) for _ in range(3)]
    for r in (1,2):
        for m in range(1,2*N+2): H[r][m]=H[r][m-1]+Fr(1,m**r)
    def feats(n,i):
        ms=[n,2*n,i,2*i,n-i,2*i-n]; f=[Fr(1)]+[H[1][m] for m in ms]
        f+=[H[1][ms[x]]*H[1][ms[y]] for x in range(6) for y in range(x,6)]
        return f+[H[2][m] for m in ms]
    rows=[]
    for n in range(N):
        acc=[Fr(0)]*34
        for i in range((n+1)//2,n+1):
            t=comb(2*n,n)*comb(2*i,i)**2*comb(i,n-i)*(-4)**(n-i); acc=[x+t*y for x,y in zip(acc,feats(n,i))]
        rows.append(acc)
    P=(1<<127)-1; r,cons=solve_mod([[fm(x,P) for x in row] for row in rows],[fm(x,P) for x in s],P)
    print('(5ii) 34 functions, rank %d, consistent: %s'%(r,cons))
    for p in [211,223]:
        v=seqmod(1,8,p,p); s=seqmod(0,1,p,p)
        def mul(X,Y):
            Z=[0]*p
            for i,x in enumerate(X):
                if x:
                    for j in range(p-i):
                        if Y[j]: Z[i+j]=(Z[i+j]+x*Y[j])%p
            return Z
        def Li(sw,al,be):
            res=[0]*p; pw=[1]+[0]*(p-1); base=[al%p,be%p]+[0]*(p-2)
            for k in range(1,p):
                pw=mul(pw,base); ik=pow(k,-sw,p); res=[(x+ik*y)%p for x,y in zip(res,pw)]
            return res
        th=lambda X:[k*x%p for k,x in enumerate(X)]
        Fs=[v,th(v),th(th(v))]; args=[(0,16),(0,32),(1,-16),(1,-32)]
        L1=[Li(1,*g) for g in args]; L2=[Li(2,*g) for g in args]
        M=[[1]+[0]*(p-1)]+L1+L2+[mul(L1[i],L1[j]) for i in range(4) for j in range(i,4)]
        basis=[mul(Fi,m) for Fi in Fs for m in M]+[[1 if k==e else 0 for k in range(p)] for e in range(3)]
        r,cons=solve_mod([[bb[k] for bb in basis] for k in range(p)],s,p)
        print('(5iii) p=%d: %d functions, rank %d, consistent: %s'%(p,len(basis),r,cons))
if __name__=='__main__':
    check4(); check5()
