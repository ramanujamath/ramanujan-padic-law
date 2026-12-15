"""S_p + Z_p with Z_p = sum_{k<p}(A+B(p+k)) [x^{p+k}](Phi_00 - G_0) z^{p+k}, the exact Frobenius-matrix defect in degrees p..2p-1
(Proposition prop:defectnext), written as a LAWDIR file 'p ch S' L' for fit_p3q2.py with NOX=1.
Usage: python3 defect_below_2p_p4.py i PMAX outdir."""
import sys, os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from math import comb
from anomalous_catalogue import SERIES
FAM={'6A':(7,2,-8),'(10,3,9)':(10,3,9),'L5':(11,3,-1),'L8':(12,4,32),'L9':(9,3,27),'(17,6,72)':(17,6,72)}
def md(x,M): x=Fr(x); return x.numerator*pow(x.denominator,-1,M)%M
def Zp(a,b,c,A,B,z,p):
    M=p**4; zz=md(z,M)
    # u_n mod p^6 up to n=p
    M6=p**6; u=[1,b]
    for n in range(1,p):
        num=((a*n*n+a*n+b)*u[n]-c*n*n*u[n-1])
        if n+1<p: u.append(num*pow((n+1)**2,-1,M6)%M6)
        else: assert num%(p*p)==0; u.append(num//(p*p))   # u_p mod p^4
    vp_=comb(2*p,p)*u[p]%M; vpm=comb(2*p-2,p-1)*u[p-1]%M
    def shifted(i0,i1):
        s=[i0,i1]  # s[-1], s[0]
        out=[i1]
        prev2,prev1=i0,i1
        for k in range(1,p):
            n=p+k; mm=n-1
            val=(2*(2*n-1)*(a*mm*mm+a*mm+b)*prev1-4*c*mm*(4*mm*mm-1)*prev2)*pow(n**3,-1,M)%M
            out.append(val); prev2,prev1=prev1,val
        return out
    r=shifted(0,1); sg=shifted(1,0)
    # F3[k] mod p: r_k(v) series mod p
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
    rv=[[1,0,0,0]]; rm1=[0,0,0,0]
    for n in range(1,p):
        w=[n%p,1,0,0]; w1=[(n-1)%p,1,0,0]
        q=mul(w1,w1); q=[(a*q[i]+a*w1[i])%p for i in range(K)]; q[0]=(q[0]+b)%p
        t1=mul([2*(2*n-1)%p,4,0,0],q)
        s2=mul(w1,w1); s2=[4*x%p for x in s2]; s2[0]-=1
        t2=[4*c*x%p for x in mul(w1,s2)]
        p2=rv[n-2] if n>=2 else rm1
        rhs=[(mul(t1,rv[n-1])[i]-mul(t2,p2)[i])%p for i in range(K)]
        rv.append(mul(rhs,inv(mul(mul(w,w),w))))
    v1=2*b
    Z=0; zp=pow(zz,p,M)
    for k in range(p):
        Dk=((vp_-v1)*r[k]+vpm*sg[k]+v1*p**3*rv[k][3])%M
        Z=(Z+(A+B*(p+k))*Dk*zp)%M; zp=zp*zz%M
    return Z
if __name__=='__main__':
    i=int(sys.argv[1]); PMAX=int(sys.argv[2]); out=sys.argv[3]
    fam,z,A,B,D=SERIES[i]; key=fam.split()[0]; a,b,c=FAM[key]
    os.makedirs(out,exist_ok=True)
    f=open(f'{out}/{i:02d}.txt','w')
    for l in open(f'{ROOT}/data/anomalous/{i:02d}.txt'):
        p,ch,S,L=l.split()
        if ch=='ERR': continue
        p=int(p)
        if p>PMAX: break
        if p<13 or any(q%p==0 for q in (z.numerator,z.denominator,c)): continue
        Sn=(int(S)+Zp(a,b,c,A,B,z,p))%p**4
        f.write(f'{p} {ch} {Sn} {L}\n'); f.flush()
