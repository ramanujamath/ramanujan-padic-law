from fractions import Fraction as Fr
from math import comb
def zag(a,b,c,K):
    u=[1,b]
    for n in range(1,K): u.append(((a*n*n+a*n+b)*u[n]-c*n*n*u[n-1])//((n+1)**2))
    return u
N=30
u=zag(7,2,-8,N+2); v=[comb(2*n,n)*u[n] for n in range(N)]
ap=[sum(comb(n,k)**2*comb(n+k,k)**2 for k in range(n+1)) for n in range(N)]
def c(n,k):
    if n==0: return 1 if k==0 else 0
    t=k*comb(2*n,n-k) + ((k+1)*comb(2*n,n-k-1) if n-k-1>=0 else 0)
    return Fr((-1)**(n-k)*t, n)
ok=all(sum(c(n,k)*ap[k] for k in range(n+1))==v[n] for n in range(N))
print('6A: v_n = sum_k c_{n,k} a_k  for n<30:', ok)
# (10,3,9) <- Apery : x = w/(1+w)^2, multiplier 1+w : [x^n]((1+w) w^k), w = x(1+w)^2
u2=zag(10,3,9,N+2); v2=[comb(2*n,n)*u2[n] for n in range(N)]
def c2(n,k):
    if n==0: return 1 if k==0 else 0
    # (1/n)[t^{n-1}] (k t^{k-1} + (k+1) t^k)(1+t)^{2n}
    t=k*comb(2*n,n-k) + ((k+1)*comb(2*n,n-k-1) if n-k-1>=0 else 0)
    return Fr(t,n)
print('(10,3,9): v_n = sum_k c2_{n,k} a_k:', all(sum(c2(n,k)*ap[k] for k in range(n+1))==v2[n] for n in range(N)))
