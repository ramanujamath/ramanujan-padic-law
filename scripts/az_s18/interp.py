"""lem:interpAZ: T (K=k+v/3), S (Pineda Montoya, K=k, germs), U=(3/2)T-(1/2)S."""
from fractions import Fraction as Fr
from math import factorial
import os,sys; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'germs.py')).read())
a,b,c,d=14,6,192,-12
def tG(n,k,lam,sc):
    # t(N,K) with N=n+sc*v, K=k+lam*sc*v : (-1)^k 3(N-2K) G(2K+1)G(2N-2K+1)G(2N-3K)/(G(K+1)^3 G(N-K+1)^3 G(N-3K+1))
    e=Fr(sc); l=Fr(lam)
    num=[(2*k,2*l*e),(2*n-2*k,(2-2*l)*e),(2*n-3*k-1,(2-3*l)*e)]
    den=[(k,l*e)]*3+[(n-k,(1-l)*e)]*3+[(n-3*k,(1-3*l)*e)]
    # handle exact zero: if eps=0 and m<0 in den -> 1/Gamma(pole)=0 exactly
    for m,ep in den:
        if m<0 and ep==0: return [Fr(0)]*3
    for m,ep in num:
        if m<0 and ep==0: raise Exception('exact pole in numerator')
    s=gq(num,den)
    lin=[Fr(3*(n-2*k)),3*(1-2*l)*e,Fr(0)]
    return [((-1)**k)*x for x in mul(lin,s)]
def Ualpha(n,sc):
    tot=[Fr(0)]*3
    for k in range(n//3+1): tot=[x+y for x,y in zip(tot,tG(n,k,Fr(1,3),sc))]
    return tot
def Spm(n,sc,ks=None):
    tot=[Fr(0)]*3
    for k in (ks if ks is not None else range(n+1)): tot=[x+y for x,y in zip(tot,tG(n,k,0,sc))]
    return [Fr(2,3)*x for x in tot]
def U(n,sc): 
    A=Ualpha(n,sc); B=Spm(n,sc); return [Fr(3,2)*x-Fr(1,2)*y for x,y in zip(A,B)]

if __name__=='__main__':
    r=deform(a,b,c,d,13,1)
    print('U_n = r_n mod v^3 for 1<=n<=12:',all(U(n,1)==r[n] for n in range(1,13)))
