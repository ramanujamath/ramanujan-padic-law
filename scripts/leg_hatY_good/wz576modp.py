import sys; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','leg_hatY'))
from fractions import Fraction as Fr
from yhat_modp import D, md, SER
from gpieces import pieces
def run(p):
    D.p=p; w=D(0,1); h=(p-1)//2; half=md(Fr(1,2),p); i8=md(Fr(-1,8),p)
    def poch(x,n):
        r=D(1)
        if n>=0:
            for i in range(n): r=r*(x+i)
        else:
            for i in range(1,-n+1): r=r/(x-i)
        return r
    def invpoch1(n):  # 1/(1+w)_n
        if n>=0: return D(1)/poch(D(1)+w,n)
        r=D(1)
        for i in range(1,-n+1): r=r*(D(1-i)+w)
        return r
    hw=D(half)+w
    def hh(n,k): return D(pow(i8,n,p)*pow(-2,k,p))*poch(hw,n+k)*poch(hw,n-k)*poch(hw,n-k)*invpoch1(n)*invpoch1(n)*invpoch1(n-k)
    def f(n,k): return (6*(D(n)+w)-2*k+1)*hh(n,k)
    def g(n,k): return 8*(D(n)+w)*(D(n)+w)*D(pow(i8,n,p)*pow(-2,k,p))*poch(hw,n+k-1)*poch(hw,n-k)*poch(hw,n-k)*invpoch1(n)*invpoch1(n)*invpoch1(n-k)
    def a(k): t=poch(hw,k)/poch(D(1)+w,k); return (6*(D(k)+w)+1)*D(pow(i8,k,p))*t*t*t
    def e(j):
        fh=D(-pow(64,j-1,p))*poch(D(md(Fr(3,2),p))+w,j-1)/D(fac(j-1))
        t=poch(hw,j)/poch(D(1)+w,j); P=D(pow(64,j,p))*t*t*t
        return fh/((D(j)+w)*(D(j)+w)*(D(j)+w)*P)
    def fac(n):
        r=1
        for i in range(1,n+1): r=r*i%p
        return r
    E=[D(0)]+[e(j) for j in range(1,h+1)]
    Ph=sum((a(k) for k in range(h+1)),D(0)); Eh=sum(E[1:],D(0))
    Q1=(Ph.b*Eh.a)%p; assert Ph.a==0
    Q2=sum((E[j]*sum((g(j,k) for k in range(1,j+1)),D(0)) for j in range(1,h+1)),D(0)).b
    Q3=sum((E[j]*sum((f(n,j) for n in range(j)),D(0)) for j in range(1,h+1)),D(0)).b
    U=pow(md(Fr(8,9),p),h,p)
    PA=md(Fr(3,2),p)*U*(Q1-Q2-Q3)%p
    return Q1,Q2%p,Q3%p,PA
if __name__=='__main__':
    for p in [13,17,19,23,29,31,37,41]:
        Q1,Q2,Q3,PA=run(p); r=pieces(SER[0],p)
        print(p,PA,r[2])
