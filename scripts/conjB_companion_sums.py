"""The companion block d2 of cor:conjBd2 at second order (obs:companion in sec/digits.tex; 2026-12-19).
d2 == (v_{p-1}/p) z^p 4c p^2 (T1 + p Y)  (mod p^4)  with
  T1 = sum_{k<p}(A+Bk) s_k z^k  (mod p^2),   Y = B sum_{k<p} s_k z^k + sum_{k<p}(A+Bk) s'_k z^k  (mod p),
  s_k = psi_k(0)/(4c) (s_0=0, s_1=1), s'_k = psi'_k(0)/(4c), varsigma_k(w) = w psi_k(w) the deformed second solution.
Checks the fitted laws (q_l = Fermat quotient of l, lambda_l = (1/p) log_p(l^{p-1}) mod p^2, Li2 = finite dilogarithm, L = L(3-p,chi_D)):
  L8 at 1/64:        T1 == -(1/2) lambda_2 - (p/2) chi L,              Y == q_2 - q_2^2/4,   u_{p-1} == chi (1 + 5 p q_2)  (mod p^2)
  (10,3,9) at 1/324: T1 == 9 (lambda_3 - 2 lambda_2) - (p/4) chi L,     Y == -18 Li2(-2) + 9 q3^2 - 36 q2 q3 + 36 q2 - 18 q3 + 13 chi L
  (10,3,9) at 1/54:  T1 == (3/4)(lambda_3 - 2 lambda_2) - (7p/16) chi L, Y == -(3/4) Li2(-2) + (3/8) q3^2 - (3/2) q2 q3 + 3 q2 - (3/2) q3 - (1/8) chi L
(found by lattice reduction on 22-46 primes 101 < p < 700 and checked on the rest).
Usage: python3 conjB_companion_sums.py PMIN PMAX"""
import sys, os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy
from conjB_eis_series import Lval
def parts(a,b,c,z,A,B,p):
    m2=p*p; m3=p**3
    zm=z.numerator*pow(z.denominator,-1,m3)%m3
    s=[0,1]
    for n in range(2,p):
        al=2*(2*n-1)*(a*(n-1)**2+a*(n-1)+b); be=4*c*(n-1)*(2*n-3)*(2*n-1)
        s.append((al*s[n-1]-be*s[n-2])*pow(n**3,-1,m3)%m3)
    def mul(P,Q): return [(P[0]*Q[0])%m3,(P[0]*Q[1]+P[1]*Q[0])%m3]
    def inv(P): i0=pow(P[0],-1,m3); return [i0,(-P[1]*i0*i0)%m3]
    psi=[[0,0]]
    for n in range(1,p):
        X=[n,1]
        al=mul([2*(2*n-1),4],[a*(n-1)**2+a*(n-1)+b,2*a*(n-1)+a])
        be=mul(mul([4*c*(n-1),4*c],[2*n-3,2]),[2*n-1,2])
        X3=inv(mul(mul(X,X),X))
        if n==1:
            bew=mul([4*c,0],mul([-1,2],[1,2])); val=mul([(-bew[0])%m3,(-bew[1])%m3],X3)
        else:
            val=mul([(u-v)%m3 for u,v in zip(mul(al,psi[n-1]),mul(be,psi[n-2]))],X3)
        psi.append(val)
    assert all((psi[k][0]-4*c*s[k])%p==0 for k in range(p))
    sp=[psi[k][1]*pow(4*c,-1,m3)%m3 for k in range(p)]
    T1=sum((A+B*k)*s[k]*pow(zm,k,m3) for k in range(p))%m2
    Y=(B*sum(s[k]*pow(zm,k,m3) for k in range(p))+sum((A+B*k)*sp[k]*pow(zm,k,m3) for k in range(p)))%p
    v=[1,2*b]
    for n in range(2,p):
        al=2*(2*n-1)*(a*(n-1)**2+a*(n-1)+b); be=4*c*(n-1)*(2*n-3)*(2*n-1)
        v.append((al*v[n-1]-be*v[n-2])*pow(n**3,-1,m3)%m3)
    return T1,Y,v[p-1]
def fq(l,p): m=p**3; return (pow(l,p-1,m)-1)//p%(p*p)
def lam(l,p): q=fq(l,p); return (q-p*pow(2,-1,p*p)*(q%p)**2)%(p*p)
def li2(x,p): return sum(pow(x%p,j,p)*pow(j*j,-1,p) for j in range(1,p))%p
def F(x,m): x=Fr(x); return x.numerator*pow(x.denominator,-1,m)%m
CASES=[('L8 1/64',(12,4,32),Fr(1,64),1,6,-4),('(10,3,9) 1/324',(10,3,9),Fr(1,324),13,80,-3),('(10,3,9) 1/54',(10,3,9),Fr(1,54),1,5,-3)]
if __name__=='__main__':
    pmin,pmax=int(sys.argv[1]),int(sys.argv[2])
    for name,(a,b,c),z,A,B,D in CASES:
        okT=okY=okU=n=0
        for p in sympy.primerange(pmin,pmax):
            if (z.numerator*z.denominator*A*B*c*D)%p==0: continue
            T1,Y,vp1=parts(a,b,c,z,A,B,p); chi=int(sympy.kronecker_symbol(D,p)); L=Lval(D,p); m2=p*p
            q2,q3=fq(2,p)%p,fq(3,p)%p
            if name.startswith('L8'):
                tT=(-F(Fr(1,2),m2)*lam(2,p)-p*chi*L*F(Fr(1,2),m2))%m2
                tY=(q2-q2*q2*F(Fr(1,4),p))%p
                u=(-vp1//p)%(p*p)*pow(1+2*p,-1,p*p)%(p*p)       # v_{p-1} = binom(2p-2,p-1) u_{p-1}, binom/p == -(1+2p)
                okU+=(u-chi*(1+5*p*q2))%(p*p)==0
            elif '324' in name:
                tT=(9*(lam(3,p)-2*lam(2,p))-p*chi*L*F(Fr(1,4),m2))%m2
                tY=(-18*li2(-2,p)+9*q3*q3-36*q2*q3+36*q2-18*q3+13*chi*L)%p
            else:
                tT=(F(Fr(3,4),m2)*(lam(3,p)-2*lam(2,p))-p*chi*L*F(Fr(7,16),m2))%m2
                tY=(-F(Fr(3,4),p)*li2(-2,p)+F(Fr(3,8),p)*q3*q3-F(Fr(3,2),p)*q2*q3+3*q2-F(Fr(3,2),p)*q3-F(Fr(1,8),p)*chi*L)%p
            n+=1; okT+=(T1-tT)%m2==0; okY+=(Y-tY)%p==0
        print(name,'primes %d<=p<%d: T1 law %d/%d, Y law %d/%d'%(pmin,pmax,okT,n,okY,n)+(', u_{p-1} law %d/%d'%(okU,n) if okU else ''),flush=True)
