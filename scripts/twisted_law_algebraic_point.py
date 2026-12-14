"""Twisted law for a good Apery-like family at the algebraic point w0 corresponding to a C-family CM value z:
   T_p = sum_{n<p} (A'+B'n)(w0) u_n w0^n  ==  psi(p) p sigma_p(A'(w0) eta)/eta   (mod p^3).
Usage: python3 twisted_law_algebraic_point.py   (runs 6A at 1/96 via Apery and L8 at 1/64 via (12,4,16,0))."""
import sympy as sp
from fractions import Fraction as Fr
w=sp.symbols('w')
def wframe(A,B,Q,s):
    x=s*w/Q
    dlogx=sp.simplify(sp.diff(x,w)*w/x)          # theta_w log x
    # theta_x = theta_w / dlogx ; (A+B theta_x)(sqrt(Q) F) = sqrt(Q)[(A + B theta_x log sqrtQ) F + (B/dlogx) theta_w F]
    k1=sp.simplify(sp.diff(sp.log(Q)/2,w)*w/dlogx)
    return sp.simplify(A+B*k1), sp.simplify(B/dlogx)

def qmul(x,y,m,M): return ((x[0]*y[0]+m*x[1]*y[1])%M,(x[0]*y[1]+x[1]*y[0])%M)

def qinv(x,m,M):
    n=(x[0]*x[0]-m*x[1]*x[1])%M; i=pow(n,-1,M); return (x[0]*i%M,(-x[1])*i%M)

def az_seq(A,B,C,D,N):
    u=[1,B]
    for n in range(1,N): 
        num=(2*n+1)*(A*n*n+A*n+B)*u[n]-n*(C*n*n+D)*u[n-1]; assert num%((n+1)**3)==0; u.append(num//((n+1)**3))
    return u


def general_law(good, Aser, Bser, z, Qcoef, s, m, w0pair, eta_pair, Dchar, pmax=250):
    Qw=1+Qcoef[0]*w+Qcoef[1]*w**2
    Ap,Bp=wframe(Aser,Bser,Qw,s)
    seq=az_seq(*good,pmax+2)
    stats={'split':[0,0],'inert':[0,0],'chars':set()}
    for p in sp.primerange(11,pmax):
        if (m*z.numerator*z.denominator*Dchar)%p==0: continue
        P=p**3; tw=sp.jacobi_symbol(m%p,p)
        fm=lambda f: f.numerator*pow(f.denominator,-1,P)%P
        w0=(fm(w0pair[0]),fm(w0pair[1])); e0=(fm(eta_pair[0]),fm(eta_pair[1]))
        def evalrat(expr):
            num,den=sp.fraction(sp.together(expr))
            def ev(poly):
                poly=sp.Poly(sp.expand(poly),w); r=(0,0); wp=(1,0)
                for c in poly.all_coeffs()[::-1]:
                    c=sp.Rational(c); cm=int(c.p)*pow(int(c.q),-1,P)%P
                    r=((r[0]+cm*wp[0])%P,(r[1]+cm*wp[1])%P); wp=qmul(wp,w0,m,P)
                return r
            return qmul(ev(num),qinv(ev(den),m,P),m,P)
        A1=evalrat(Ap); B1=evalrat(Bp)
        T=(0,0); wp=(1,0)
        for n in range(p):
            coef=((A1[0]+n*B1[0])%P,(A1[1]+n*B1[1])%P); term=qmul(coef,wp,m,P)
            T=((T[0]+term[0]*seq[n])%P,(T[1]+term[1]*seq[n])%P); wp=qmul(wp,w0,m,P)
        Ae=qmul(A1,e0,m,P); sAe=Ae if tw==1 else (Ae[0],(-Ae[1])%P)
        pred=qmul(sAe,qinv(e0,m,P),m,P)
        best=None
        for name,psi in (('chi_D',sp.jacobi_symbol(Dchar%p,p)),('chi_D*(m/p)',sp.jacobi_symbol(Dchar%p,p)*tw)):
            pr=((psi*p*pred[0])%P,(psi*p*pred[1])%P)
            if (T[0]-pr[0])%P==0 and (T[1]-pr[1])%P==0: best=name
        key='split' if tw==1 else 'inert'
        stats[key][0]+= best is not None; stats[key][1]+=1; stats['chars'].add(best)
    return Ap,Bp,stats

if __name__ == '__main__':
    print('L8 1/64 :', general_law((12,4,16,0),1,6,Fr(1,64),(8,16),1,3,(Fr(7,4),Fr(-1)),(Fr(4),Fr(-2)),-4)[2])
    print('6A 1/96 :', general_law((17,5,1,0),1,5,Fr(1,96),(-2,1),1,6,(Fr(49),Fr(-20)),(Fr(5),Fr(-2)),-8)[2])
