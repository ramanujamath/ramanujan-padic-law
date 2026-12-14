"""(10,3,9) at z = 1/100 via the good family (7,3,81,0) at the rational point w0 = -1/81.
x = -w/(1-9w)^2, multiplier 1-9w.  v_n = sum_k c_{n,k} g_k with c_{n,k} = (-1)^k 9^(n-k) (2k+1)/(n+k+1) C(2n,n-k)."""
from fractions import Fraction as Fr
from math import comb
def zag(a,b,c,K):
    u=[1,b]
    for n in range(1,K): u.append(((a*n*n+a*n+b)*u[n]-c*n*n*u[n-1])//((n+1)**2))
    return u
def az(A,B,C,D,K):
    g=[1,B]
    for n in range(1,K):
        num=(2*n+1)*(A*n*n+A*n+B)*g[n]-n*(C*n*n+D)*g[n-1]; assert num%((n+1)**3)==0; g.append(num//((n+1)**3))
    return g
def c(n,k): return Fr((-1)**k*9**(n-k)*(2*k+1)*comb(2*n,n-k), n+k+1)
if __name__=='__main__':
    N=40
    u=zag(10,3,9,N+2); v=[comb(2*n,n)*u[n] for n in range(N)]
    g=az(7,3,81,0,N+2)
    print('identity v_n = sum c_{n,k} g_k for n<40:', all(sum(c(n,k)*g[k] for k in range(n+1))==v[n] for n in range(N)))
    # full series check: sum (A+Bn) v_n z^n  vs  (1-9w0)(A'+B' k) structure
    z=Fr(1,100); w0=Fr(-1,81)
    print('x(w0) =', -w0/(1-9*w0)**2)

def legendre(a,p):
    a%=p
    if a==0: return 0
    return 1 if pow(a,(p-1)//2,p)==1 else -1
def analyse(pmax=200):
    primerange=lambda a,b: [q for q in range(a,b) if q>1 and all(q%d for d in range(2,int(q**0.5)+1))]
    res=[]
    for p in primerange(11,pmax):
        P3=p**3
        g=az(7,3,81,0,p+2); u=zag(10,3,9,p+2)
        w0=(-pow(81,-1,P3))%P3; z=pow(100,-1,P3)
        T=sum((5+20*k)*g[k]*pow(w0,k,P3) for k in range(p))%P3
        S=sum((3+16*n)*comb(2*n,n)*u[n]*pow(z,n,P3) for n in range(p))%P3
        chi=legendre(-3,p)
        q2=((pow(2,p-1,p*p)-1)//p)%p; q5=((pow(5,p-1,p*p)-1)//p)%p; q3=((pow(3,p-1,p*p)-1)//p)%p
        Tc=(T-5*chi*p)%P3==0
        Xs=((S-3*chi*p)%P3)
        X=(chi*(Xs//(p*p)))%p if Xs%(p*p)==0 else None
        res.append((p,Tc,X,(2*q2-q5)%p))
    return res
if __name__=='__main__':
    r=analyse()
    print('T_p clean mod p^3 (good family at w0=-1/81):', sum(x[1] for x in r),'/',len(r))
    print('X_p == 2q2-q5:', sum(x[2]==x[3] for x in r),'/',len(r))
