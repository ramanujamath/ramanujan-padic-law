"""Round 26 for (17,6,72) (E): rem:Rroute in sec/digits.tex.
 (1) exact, p=11,13, as series in u (deg<=4) and e (deg<=1): the shifted Strehl identity with the kernel
     W(m,k) = (1+2u)_{m+k}/((1+u)_k (1+u+e)_k (m-k)!) and Mt_k = sum_j C(k+u,j+u) C(k+u+e,j+u+e) C(2j+2u,k+u) (normalized Gamma binomials),
     summed against (2m+1+2u) over m<p, equals sum_j [(1+2u)_{p+j}/(p-1-j)!]^2/((1+u)_j^3 (1+u+e)_j (2j+1+2u));
 (2) mod p, the same equals 2u Mt_{p-1}/((1+u)_{p-1}(1+u+e)_{p-1}) + 2u^2 sum_{k<=p-2} (-1)^k k!(1+2u)_k/((1+u)_k(1+u+e)_k(k+1+u)) Mt_k.
 (3) mod p, 11<=p<hi: C = sum (-1)^k y'_k/(k+1)^2 == -(9/16)B - (27/2)q_p(2)^3 and D = sum (-1)^k y''_k/(k+1) == (47/16)B - (27/2)q_p(2)^3 (not proved).
Usage: python3 r_kernel_eps.py hi"""
from fractions import Fraction as Fr
DU,DE=4,1
def mul(A,B):
    C={}
    for (a,b),x in A.items():
        for (c,d),y in B.items():
            if a+c<=DU and b+d<=DE: C[(a+c,b+d)]=C.get((a+c,b+d),0)+x*y
    return C
def add(A,B,s=1):
    C=dict(A)
    for k,v in B.items(): C[k]=C.get(k,0)+s*v
    return C
def lin(c,cu,ce): return {k:Fr(v) for k,v in {(0,0):c,(1,0):cu,(0,1):ce}.items() if v}
def inv(A):
    a0=A[(0,0)]; N={k:v/a0 for k,v in A.items() if k!=(0,0)}
    R={(0,0):Fr(1)}; P={(0,0):Fr(1)}
    for i in range(DU+DE):
        P=mul(P,N); R=add(R,P,(-1)**(i+1))
    return {k:v/a0 for k,v in R.items()}
def poch(n,cu,ce):  # (1+c)_n , c = cu u + ce e ; n may be negative: Gamma(1+n+c)/Gamma(1+c)
    r={(0,0):Fr(1)}
    if n>=0:
        for i in range(1,n+1): r=mul(r,lin(i,cu,ce))
        return r
    for i in range(n+1,1): r=mul(r,lin(i,cu,ce))
    return inv(r)
def ipoch(n,cu,ce):
    if n>=0: return inv(poch(n,cu,ce))
    r={(0,0):Fr(1)}
    for i in range(n+1,1): r=mul(r,lin(i,cu,ce))
    return r
def Cb(n,s,k,t): return mul(poch(n,*s),mul(ipoch(k,*t),ipoch(n-k,s[0]-t[0],s[1]-t[1])))
from math import factorial
for p in (11,13):
    U=(1,0); UE=(1,1); U2=(2,0)
    Mt=[]
    for k in range(p):
        S={}
        for j in range(k+1):
            S=add(S,mul(mul(Cb(k,U,j,U),Cb(k,UE,j,UE)),Cb(2*j,U2,k,U)))
        Mt.append(S)
    def W(m,k): return mul(poch(m+k,2,0),mul(ipoch(k,1,0),mul(ipoch(k,1,1),{(0,0):Fr(1,factorial(m-k))})))
    LHS={}
    for m in range(p):
        inner={}
        for k in range(m+1): inner=add(inner,mul(W(m,k),Mt[k]))
        LHS=add(LHS,mul(lin(2*m+1,2,0),inner))
    RHS={}
    for j in range(p):
        b=mul(poch(p+j,2,0),{(0,0):Fr(1,factorial(p-1-j))}); b=mul(b,b)
        RHS=add(RHS,mul(b,mul(mul(ipoch(j,1,0),mul(ipoch(j,1,0),ipoch(j,1,0))),mul(ipoch(j,1,1),inv(lin(2*j+1,2,0))))))
    md=lambda x: x.numerator*pow(x.denominator,-1,p)%p
    print(p,'exact LHS==RHS:',all(LHS.get(k,0)==RHS.get(k,0) for k in set(LHS)|set(RHS)))
    # mod p kernel form
    K={}
    K=add(K,mul(lin(0,2,0),mul(Mt[p-1],inv(mul(poch(p-1,1,0),poch(p-1,1,1))))))
    for k in range(p-1):
        w=mul({(0,0):Fr((-1)**k*factorial(k))},mul(poch(k,2,0),mul(ipoch(k,1,0),mul(ipoch(k,1,1),inv(lin(k+1,1,0))))))
        K=add(K,mul(mul(lin(0,0,0) if False else {(2,0):Fr(2)},w),Mt[k]))
    print('  mod p kernel form, coefficients u^a e^b (a<=4,b<=1):', all((md(LHS.get(k,0))-md(K.get(k,0)))%p==0 for k in [(a,b) for a in range(5) for b in range(2)]))
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from f72_DL_fast import primes, bmod
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 160
bad = [0, 0]; n = 0
for p in primes(11, hi):
    n += 1; I = lambda z: pow(z % p, -1, p); q2 = (pow(2, p - 1, p * p) - 1) // p % p; B = bmod(p) % p
    def ml(A, C): return [(A[0] * C[0]) % p, (A[0] * C[1] + A[1] * C[0]) % p, (A[0] * C[2] + A[1] * C[1] + A[2] * C[0]) % p]
    def iv(A):
        i0 = I(A[0]); r1 = (-A[1] * i0) * i0 % p; r2 = (-(A[1] * r1 + A[2] * i0)) * i0 % p; return [i0, r1, r2]
    y = [[1, 0, 0]]
    for k in range(1, p - 1):
        X = [k, 1, 0]; X1 = [k - 1, 1, 0]; t = ml([7 * k % p, 7, 0], X1); t[0] = (t[0] + 2) % p
        a_ = ml(t, y[k - 1]); b_ = ml(ml(X1, X1), y[k - 2] if k >= 2 else [0, 0, 0])
        y.append(ml([(a_[i] + 8 * b_[i]) % p for i in range(3)], iv(ml(X, X))))
    Cs = sum((-1)**k * y[k][1] * I((k + 1)**2) for k in range(p - 1)) % p
    Ds = sum((-1)**k * y[k][2] * I(k + 1) for k in range(p - 1)) % p
    bad[0] += (Cs + 9 * B * I(16) + 27 * q2**3 * I(2)) % p != 0
    bad[1] += (Ds - 47 * B * I(16) + 27 * q2**3 * I(2)) % p != 0
print('(3) at %d primes 11<=p<%d, failures for C, D:' % (n, hi), bad)
