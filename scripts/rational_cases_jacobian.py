"""Rational-W anomalous series via pull-back to a good family at a rational point w0.
For each case: S_p = sum_{n<p}(A+Bn)C(2n,n)u_n z^n,  T_p = sum_{k<p}(A'+B'k)g_k w0^k,
x = s*w/Q(w), J = theta_w log x, A' = A + B*theta_w log sqrt(Q)/J, B' = B/J.
Reports: is T_p ≡ A' chi' p mod p^3 (good family clean?), its defect Y_p, and the
fit of X_p (S) and Y_p (T) to Fermat quotients."""
from fractions import Fraction as Fr
from math import comb
import sys; sys.path.insert(0,'scripts')
from rational_case_10_3_9 import zag, az, legendre
def primes(a,b): return [q for q in range(a,b) if q>1 and all(q%d for d in range(2,int(q**.5)+1))]
def md(x,M): x=Fr(x); return x.numerator*pow(x.denominator,-1,M)%M
def fq(a,p): a=Fr(a); return (md(a,p*p)**(p-1)%(p*p)-1)//p%p if False else ((pow(md(a,p*p),p-1,p*p)-1)//p)%p
# (label, zagier triple, A,B,z, good family az params, s, Q coeffs [q0,q1,q2], w0, char modulus for S, for T)
CASES=[
 ('(10,3,9) 1/100',(10,3,9),3,16,Fr(1,100),(7,3,81,0),-1,(1,-9),Fr(-1,81)),
 ('(10,3,9) -1/12',(10,3,9),3,8,Fr(-1,12),(7,3,81,0),-1,(1,-9),Fr(1,27)),
 ('(17,6,72) 1/81',(17,6,72),4,35,Fr(1,81),(10,4,64,0),1,(1,8),Fr(1,64)),
 ('(17,6,72) -1/64',(17,6,72),3,10,Fr(-1,64),(7,3,81,0),1,(1,9),Fr(-1,81)),
]
def run(pmax=120):
    for lab,(a,b,c),A,B,z,gp,s,(r0,r1),w0 in CASES:
        sq=r0+r1*w0; Q=sq*sq
        assert s*w0/Q==z, lab
        dQ=2*r1*sq; J=1-w0*dQ/Q; k1=(w0*dQ/(2*Q))/J
        Ap=A+B*k1; Bp=B/J
        print(lab,' w0=',w0,' sqrtQ=',sq,' J=',J,"A'=",Ap,"B'=",Bp)
        rows=[]
        for p in primes(13,pmax):
            if any(Fr(t).numerator%p==0 or Fr(t).denominator%p==0 for t in (z,w0,sq,J,Ap,Bp)): continue
            M=p**3
            u=zag(a,b,c,p+1); g=az(*gp,p+1)
            S=sum((A+B*n)*comb(2*n,n)*u[n]*pow(md(z,M),n,M) for n in range(p))%M
            T=sum(md(Ap+Bp*k,M)*g[k]*pow(md(w0,M),k,M) for k in range(p))%M
            rows.append((p,S,T))
        yield lab,(z,w0,sq,J,Ap,Bp,A),rows
if __name__=='__main__':
    for lab,(z,w0,sq,J,Ap,Bp,A),rows in run():
        # find chi for S and T: residue mod p^2 / p
        out=[]
        for p,S,T in rows:
            sS=md(Fr(S%(p*p)//p),p)*pow(md(A,p),-1,p)%p; sT=md(Fr(T%(p*p)//p),p)*pow(md(Ap,p),-1,p)%p
            sS=1 if sS==1 else -1 if sS==p-1 else None; sT=1 if sT==1 else -1 if sT==p-1 else None
            Tclean=None if sT is None else (T-md(Ap*sT*p,p**3))%(p**3)==0
            out.append((p,sS,sT,Tclean))
        print('  primes',len(out),' S mod p^2 = A*chi*p:',sum(o[1] is not None for o in out),
              ' T mod p^2 = A\'*chi\'*p:',sum(o[2] is not None for o in out),' T clean mod p^3:',sum(bool(o[3]) for o in out))
        print('  chi_S==chi_T:',sum(o[1]==o[2] for o in out),'/',len(out))
