import sys; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','leg_hatY'))
from fractions import Fraction as Fr
def poch(x,n):
    r=x*0+1
    if n>=0:
        for i in range(n): r=r*(x+i)
    else:
        for i in range(1,-n+1): r=r/(x-i)
    return r
def hh(n,k,w):
    return Fr(-1,8)**n*Fr(-2)**k*poch(Fr(1,2)+w,n+k)*poch(Fr(1,2)+w,n-k)**2/(poch(1+w,n)**2*poch(1+w,n-k))
def f(n,k,w): return (6*(n+w)-2*k+1)*hh(n,k,w)
def g(n,k,w): return 16*(n+w)**2/(2*(n+w)+2*k-1)*hh(n,k,w)
def a(k,w): return (6*(k+w)+1)*Fr(-1,8)**k*(poch(Fr(1,2)+w,k)/poch(1+w,k))**3
if __name__=='__main__':
    w=Fr(2,7)
    # WZ identity
    print(all(f(n,k-1,w)-f(n,k,w)==g(n+1,k,w)-g(n,k,w) for n in range(6) for k in range(1,9)))
    for m in range(1,8):
        lhs=sum(a(n,w) for n in range(m))
        rhs=sum(g(m,k,w)-g(0,k,w) for k in range(1,m+1))+sum(f(n,m,w) for n in range(m))
        print(m, lhs==rhs)
