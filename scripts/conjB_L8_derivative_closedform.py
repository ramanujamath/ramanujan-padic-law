"""obs:L8deriv and lem:T1half in sec/digits.tex (2026-12-19). L8 = C-family (12,4,32), z = 1/64, A=1, B=6.
(1) closed form of s'_n = psi'_n(0)/(4c) (w-derivative of the deformed companion), checked exactly for n < 60:
    s'_n + 2 s_n = sum_k t(n,k) g1(n,k)  (g1 below; E,F,N0..N7 chi_{-4}-twisted partial sums), and 4 s_n = sum_k t(n,k) g0(n,k).
(2) lem:T1half: T1 == (1/4) sum_{n<=h} (1+6n) z^n sum_k t(n,k) g0(n,k)  (mod p), h=(p-1)/2; the analogous restriction fails for Y.
(3) (separately, work/hifit.py) the restricted and high-range parts of Y are not combinations of 1, q2, q2^2, chi L, B_{p-3}, chi, chi q2.
Usage: python3 conjB_L8_derivative_closedform.py"""
import sys, os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from math import factorial as f
from conjB_companion_sums import parts
a,b,c=12,4,32
def varsigma(N):
    def mul(A,B): return [sum(A[i]*B[j-i] for i in range(j+1)) for j in range(3)]
    def inv(A):
        i0=1/A[0]; return [i0,-A[1]*i0*i0,(A[1]*A[1]*i0-A[2])*i0*i0]
    ym2=[Fr(1),Fr(0),Fr(0)]; ym1=[Fr(0)]*3; out=[ym1]
    for k in range(1,N):
        X=[Fr(k),Fr(1),Fr(0)]
        Pk=mul([Fr(2*(2*k-1)),Fr(4),Fr(0)],[Fr(a*k*k-a*k+b),Fr(2*a*k-a),Fr(a)])
        Qk=mul(mul([Fr(4*c*(k-1)),Fr(4*c),Fr(0)],[Fr(2*k-3),Fr(2),Fr(0)]),[Fr(2*k-1),Fr(2),Fr(0)])
        y=mul([x-z_ for x,z_ in zip(mul(Pk,ym1),mul(Qk,ym2))],inv(mul(mul(X,X),X))); out.append(y); ym2,ym1=ym1,y
    return out
def build(M):
    def ps(g):
        out=[Fr(0)]
        for m in range(M): out.append(out[-1]+g(m))
        return out
    H=ps(lambda m:Fr(1,m+1)); H2=ps(lambda m:Fr(1,(m+1)**2)); O=ps(lambda m:Fr(1,2*m+1)); O2=ps(lambda m:Fr(1,(2*m+1)**2))
    E=ps(lambda m:Fr((-1)**m,(2*m+1)**2)); F=ps(lambda m:Fr((-1)**m,2*m+1))
    S=dict(H=H,H2=H2,O=O,O2=O2,E=E,F=F)
    S['N0']=ps(lambda m:(-1)**m*H[m]/(2*m+1)**2); S['N1']=ps(lambda m:(-1)**m*O[m]/(2*m+1)**2)
    S['N2']=ps(lambda m:(-1)**m*H[m]/(2*m+1)); S['N3']=ps(lambda m:(-1)**m*O[m]/(2*m+1))
    S['N4']=ps(lambda m:(-1)**m*H2[m]/(2*m+1)); S['N5']=ps(lambda m:(-1)**m*O2[m]/(2*m+1)); S['N7']=ps(lambda m:E[m]/(2*m+1))
    return S
def tnk(n,k): return Fr(f(2*n)*f(2*k)*f(2*n-2*k), f(n)*f(k)**3*f(n-k)**3)
def g0(n,k,S):
    return S['E'][k]+S['F'][k]*(S['H'][k]-S['H'][n-k]+S['O'][n-k]-S['O'][k])
def g1(n,k,S):
    A_,B_,C_,D_=S['H'][k],S['H'][n-k],S['O'][k],S['O'][n-k]; On=S['O'][n]; de=A_-B_+D_-C_
    Q=-A_*A_/2+A_*B_/2+A_*D_/2+B_*C_/2-B_*D_+C_*C_/2-Fr(3,2)*C_*D_+D_*D_
    return (S['E'][k]*(On/2+Fr(3,2)*D_-B_/2)+S['F'][k]*(Q+On*de/2-S['H2'][k]/4-S['O2'][k]/2-S['O2'][n-k])
            +S['N0'][k]/2-Fr(3,2)*S['N1'][k]+S['N4'][k]/4-S['N5'][k]/2-S['N7'][k]+(S['N2'][k]-S['N3'][k])*de/2)
def modp(x,p):
    num,den=x.numerator,x.denominator; assert den%p, 'pole'
    return num*pow(den,-1,p)%p
if __name__=='__main__':
    N=60; vs=varsigma(N); S=build(2*N+2); s=[x[1]/128 for x in vs]; sd=[x[2]/128 for x in vs]
    print('(1) 4 s_n closed form, n<60:', all(4*s[n]==sum(tnk(n,k)*g0(n,k,S) for k in range(n+1)) for n in range(N)))
    print("(1) s'_n closed form, n<60:", all(sd[n]+2*s[n]==sum(tnk(n,k)*g1(n,k,S) for k in range(n+1)) for n in range(N)))
    z=Fr(1,64)
    for p in [11,13,17,19,23,29,31,37,41,43]:
        h=(p-1)//2; S=build(2*p+2); T1,Y,_=parts(a,b,c,z,1,6,p)
        r0=sum((1+6*n)*z**n*sum(tnk(n,k)*g0(n,k,S) for k in range(n+1)) for n in range(h+1))/4
        r1=sum((1+6*n)*z**n*sum(tnk(n,k)*g1(n,k,S) for k in range(n+1)) for n in range(h+1))
        sr=sum(z**n*sum(tnk(n,k)*g0(n,k,S) for k in range(n+1)) for n in range(h+1))/4
        print('(2) p=%d: T1 half-range %s, Y half-range %s'%(p, modp(r0,p)==T1%p, modp(6*sr+r1-2*r0,p)==Y%p))
