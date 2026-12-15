"""Companion sums at the Apery points of the 25 series of 6A and (10,3,9) (Observation obs:companionL).
s~_k: second solution of Apery's recurrence, s~_0 = 0, s~_1 = 1 (k < p).  At each split prime p and both embeddings of sqrt m,
C_p = w0 * sum_{k<p} (alpha + beta k) s~_k w0^k  (mod p), alpha, beta, w0 as in good_side_p4_all.py.
Fit C_p = mu L(3-p,chi_D) + mu' L(3-p,chi_D')  (mu, mu' in Q(sqrt m)) on NFIT primes by LLL, check on the rest.
Usage: python3 companion_sum_good_side.py PMAX i1 i2 ...  (NFIT env, default 25; 70 for series 10 and 22)."""
import sys, math
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from sympy import primerange, sqrt_mod, jacobi_symbol, factorint
from anomalous_catalogue import SERIES
def sqf(n):
    r=1
    for q,e in factorint(abs(n)).items():
        if e%2: r*=q
    return r if n>0 else -r
def md(x,M): x=Fr(x); return x.numerator*pow(x.denominator,-1,M)%M
a,b,c,d=17,5,1,0
def apery_mod(N,M):
    g=[1,5]
    for n in range(1,N-1):  # (n+1)^3 g_{n+1} = (2n+1)(17n^2+17n+5) g_n - n^3 g_{n-1}
        g.append(((2*n+1)*(a*n*n+a*n+b)*g[n]-n*(c*n*n+d)*g[n-1])*pow((n+1)**3,-1,M)%M)
    return g
def F3(p):
    K=4
    def mul(P,Q):
        R=[0]*K
        for i in range(K):
            for j in range(K-i): R[i+j]=(R[i+j]+P[i]*Q[j])%p
        return R
    def inv(P):
        R=[0]*K; R[0]=pow(P[0],-1,p)
        for k in range(1,K): R[k]=-sum(P[i]*R[k-i] for i in range(1,k+1))*R[0]%p
        return R
    r=[[1,0,0,0]]
    for n in range(1,p):
        w=[n%p,1,0,0]; w1=[(n-1)%p,1,0,0]
        q=mul(w1,w1); q=[(a*q[i]+a*w1[i])%p for i in range(K)]; q[0]=(q[0]+b)%p
        t1=mul([(2*n-1)%p,2,0,0],q)
        s=mul(w1,w1); s=[c*x%p for x in s]; s[0]=(s[0]+d)%p
        t2=mul(w1,s)
        p2=r[n-2] if n>=2 else [0]*K
        rhs=[(mul(t1,r[n-1])[i]-mul(t2,p2)[i])%p for i in range(K)]
        r.append(mul(rhs,inv(mul(mul(w,w),w))))
    return r
def run(i,PMAX):
    fam,z,A,B,D=SERIES[i]; sg=-1 if fam.startswith('6A') else 1
    disc=1+4*z if sg==-1 else 1-4*z
    nd=disc.numerator*disc.denominator; m=sqf(nd); s=Fr(math.isqrt(nd//m),disc.denominator)
    bb=(2*z+1) if sg==-1 else (1-2*z)
    dat={int(l.split()[0]):int(l.split()[1]) for l in open(f'{ROOT}/data/anomalous/{i:02d}.txt')}
    out=[]
    for p in primerange(17,PMAX):
        if p not in dat or any(q%p==0 for q in (z.numerator,z.denominator,s.numerator,s.denominator,A,m)) or jacobi_symbol(m%p,p)!=1: continue
        M=p**4; g=apery_mod(p,M); 
        # u_{p-1} mod p, u_p - u_1 /p^3
        M7=p**7; gg=[1,5]
        for n in range(1,p):
            num=((2*n+1)*(a*n*n+a*n+b)*gg[n]-n*(c*n*n+d)*gg[n-1])
            if n+1<p: gg.append(num*pow((n+1)**3,-1,M7)%M7)
            else: gg.append(num//p**3)
        gam=(gg[p]-5)%M; 
        st=[0,1]
        for n in range(2,p): st.append(((2*n-1)*(a*(n-1)**2+a*(n-1)+b)*st[n-1]-(n-1)*(c*(n-1)**2+d)*st[n-2])*pow(n**3,-1,p)%p)
        f3=F3(p)
        r=sqrt_mod(m,M); row=[]
        for rr in (r,-r):
            sd=md(s,M)*rr%M
            w0=(md(bb,M)-sd)*pow(2*md(z,M),-1,M)%M
            Q=(1-w0)%M if sg==-1 else (1+w0)%M
            ratio=(w0*(1-w0)*pow(1+w0,-1,M) if sg==-1 else w0*(1+w0)*pow(1-w0,-1,M))%M
            al=(A*Q+B*ratio*sg)%M; be=B*ratio*Q*pow(w0,-1,M)%M
            T=0; wn=1
            for n in range(p): T=(T+(al+be*n)*g[n]*wn)%M; wn=wn*w0%M
            e=(T-al*dat[p]*p)%M
            t=e//p**3%p if e%p**3==0 else None
            wp=w0%p
            f1=wp*sum((al+be*k)*st[k]*pow(wp,k,p) for k in range(p))%p
            f2=wp*sum((al+be*k)*f3[k][3]*pow(wp,k,p) for k in range(p))%p
            row.append((t,f1,f2,al%p, gam%p**4//p**3 if gam%p**3==0 else 'g!', gg[p-1]%p))
        out.append((p,dat[p],row))
    return out
import json
from fit_p2 import lll_fit
import cypari2; pari=cypari2.Pari()
def table(path):
    t={}
    for l in open(path):
        a_=l.split()
        if a_[1]!='ERR': t[int(a_[0])]=int(a_[1])
    return t
def one(i,PMAX,NFIT=int(__import__("os").environ.get("NFIT",25))):
    fam,z,A,B,D=SERIES[i]; sg=-1 if fam.startswith('6A') else 1
    disc=1+4*z if sg==-1 else 1-4*z; m=sqf(disc.numerator*disc.denominator)
    D2=int(pari.coredisc(D*m))
    L1=table(f'{ROOT}/data/lvals/odd_{D}.txt'); L2=table(f'{ROOT}/data/lvals/odd_{D2}.txt')
    R=[]
    for p,ch,row in run(i,PMAX):
        if p not in L1 or p not in L2: continue
        r=sqrt_mod(m,p**4)%p
        ab=lambda x0,x1: ((x0+x1)*pow(2,-1,p)%p,(x0-x1)*pow(2*r,-1,p)%p)
        R.append((p,ab(row[0][1],row[1][1]),L1[p],L2[p], row[0][5]))
    res=dict(i=i,series=f'{fam} at {z}',D=D,D2=D2,m=m,primes=len(R))
    for comp in (0,1):
        rows=[(x[0],x[1][comp]) for x in R]; feats=[[x[2] for x in R],[x[3] for x in R]]
        sol=lll_fit(rows[:NFIT],[f[:NFIT] for f in feats]); bb=min(sol,key=lambda v:max(map(abs,v)))
        ok=sum(1 for j in range(NFIT,len(R)) if bb[-1]%R[j][0] and sum(bb[k]*feats[k][j] for k in range(2))*pow(bb[-1],-1,R[j][0])%R[j][0]==rows[j][1])
        res['ab'[comp]]=[str(Fr(c,bb[-1])) for c in bb[:-1]]; res['ab'[comp]+'_heldout']=f'{ok}/{len(R)-NFIT}'
    res['eps']=sorted(set(x[4] for x in R))
    return res
if __name__=='__main__':
    PMAX=int(sys.argv[1]); out=[]
    for i in map(int,sys.argv[2:]):
        r=one(i,PMAX); print(json.dumps(r),flush=True)
