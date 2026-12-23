"""(17,6,72), thm:f72DLred: the truncated sums mod p^4 and the conditions (C0)-(C3) at many primes (fast, Z/p^4)."""
import sys
import os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from f72_DL_fast import primes, bmod
def sums(p):
    P=p**4
    def inv(x): return pow(x%P,-1,P)
    # power series in w mod (P, w^3): signed 6A y_r(w) and S_r(w)
    def mul(A,B): return [(A[0]*B[0])%P,(A[0]*B[1]+A[1]*B[0])%P,(A[0]*B[2]+A[1]*B[1]+A[2]*B[0])%P]
    def sinv(A):
        i0=inv(A[0]); r1=(-A[1]*i0)%P*i0%P; r2=(-(A[1]*r1+A[2]*i0))%P*i0%P
        return [i0,r1,r2]
    y=[[1,0,0]]; ym1=[0,0,0]; S=[[0,0,0]]; Sm1=[1,0,0]
    A0=A1=A2=BKK=BaK=Baa=sig=0
    H=0;H2=0
    inv2=inv(2)
    for r in range(1,p):
        x=[r,1,0]; x1=[r-1,1,0]
        t=mul([7*r%P,7,0],x1); t=[(t[0]+2)%P,t[1],t[2]]
        ix2=sinv(mul(x,x)); x1sq=mul(x1,x1)
        def step(prev,prev2):
            a_=mul(t,prev); b_=mul(x1sq,prev2)
            return mul([(-a_[i]+8*b_[i])%P for i in range(3)],ix2)
        yn=step(y[-1],y[-2] if r>=2 else ym1); Sn=step(S[-1],S[-2] if r>=2 else Sm1)
        y.append(yn); S.append(Sn)
        Hp,H2p=H,H2
        H=(H+inv(r))%P; H2=(H2+inv(r*r))%P
        cr=((-1)**(r-1))*inv(r*pow(8,r,P))%P
        f0,f1,f2=yn
        A0+=cr*f0; A1+=cr*(f1-f0*H); A2+=-cr*f0*Hp
        BKK+=cr*(f2-f1*H+f0*(H*H+H2)*inv2); BaK+=cr*(-f1*Hp+f0*Hp*H); Baa+=cr*f0*(Hp*Hp-H2p)*inv2
        sig+=cr*Sn[2]
    q=(pow(8,p-1,p**5)-1)//p%P
    return dict(A0=A0%P,A1=A1%P,A2=A2%P,BKK=BKK%P,BaK=BaK%P,Baa=Baa%P,sig=sig%P,q=q,B=bmod(p))
def conds(p):
    s=sums(p); P=p**4; I=lambda x:pow(x,-1,P)
    A0,A1,A2,BKK,BaK,Baa,sg,q,B=[s[k] for k in ('A0','A1','A2','BKK','BaK','Baa','sig','q','B')]
    C1=(p*(A0+q)+p*p*(A0*q-A1+A2)+p**3*(-A1*q*I(3)+A2*q+B*I(12)-BKK*I(3)-BaK*I(3)+Baa+sg*I(12)))%P
    C2=(p*p*(2*A0*q-2*A1+2*A2+q*q)+p**3*(2*A0*q*q-4*A1*q+6*A2*q+23*B*I(24)+2*BKK-4*BaK+6*Baa))%P
    C3=(4*A0*q*q-8*A1*q+8*A2*q+3*B*I(2)+8*BKK-8*BaK+8*Baa+4*q**3*I(3)-sg)%p
    C0=(-8*A1*q+16*BKK-8*BaK-sg-11*B)%p
    ell=(q-p*q*q*I(2)+p*p*q**3*I(3))%p**3
    log=(A0+ell)%p**3==0
    return dict(C0=C0==0,C1=C1==0,C2=C2==0,C3=C3==0,log_A0=log), s
def ak_check(p):
    """compare a_p, kappa_p predicted by thm:f72DLred with the ones read off from r_p(pv) (f72_kappa_fit.alpha_h)"""
    from f72_kappa_fit import alpha_h
    P=p**4; I=lambda x:pow(x,-1,P); s=sums(p); h,al=alpha_h(p)
    a0=al[0]; kap=(al[1]-3*a0)%P
    kpred=p**3*(16*s['BKK']-401*s['B']*I(9))%P
    apred=(kpred+16*s['A1']*p*p+p**3*(182*s['B']*I(9)-2*s['sig']))%P
    return (kap-kpred)%P==0 and (a0-apred)%P==0
if __name__=='__main__':
    lo,hi=int(sys.argv[1]),int(sys.argv[2]); akmax=int(sys.argv[3]) if len(sys.argv)>3 else 400
    bad=0; n=0; nak=0; badak=0
    for p in primes(lo,hi):
        if p<11: continue
        c,_=conds(p); n+=1
        if not all(c.values()): bad+=1; print(p,c,flush=True)
        if p<akmax:
            nak+=1
            if not ak_check(p): badak+=1; print('a_p/kappa_p mismatch',p,flush=True)
    print('(C0)-(C3) and the log congruence for a_0: primes',n,'failures',bad)
    print('a_p, kappa_p of the theorem against r_p(pv): primes',nak,'failures',badak)
