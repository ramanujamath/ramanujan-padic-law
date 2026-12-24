"""Exact check of Lemma lem:Tnident (sec/digits.tex) and of every step of its proof.
T(n) = sum_{1<=j<=k<=n} (-1)^(k-j) a_k/(j^2 a_j), a_k = C(n,k)C(n+k,k),
     = sum_{i<=n} (2(-1)^(i-1)-1)/i^2 = H2_n - H2_{floor(n/2)}.
Steps: (i) G-telescoping, (ii) c_{n,k}-c_{n-1,k} = e(n,k), (iii) V(n)+V(n-1) = (-1)^n/n^2,
(iv) T(n) = 2A_n - (-1)^n V(n).  Usage: python3 verify_Tn.py [NMAX]"""
import sys
from fractions import Fraction as F
from math import comb, factorial as fa
N = int(sys.argv[1]) if len(sys.argv) > 1 else 80
def a(n,k): return comb(n,k)*comb(n+k,k) if 0 <= k <= n else 0
def H2(n): return sum(F(1,i*i) for i in range(1,n+1))
def A(n): return sum(F((-1)**(m-1),m*m) for m in range(1,n+1))
def G(n,k): return 0 if k == 0 else 2*(-1)**(k-1)*comb(n-1,k-1)*comb(n+k-1,k-1)
def e(n,k): return F(2*(-1)**(n+k-1)*fa(k)**2*fa(n-k-1), n*fa(n+k))
def cvec(n):
    c=[2*A(n)]
    for m in range(1,n+1): c.append(c[-1]+(-1)**n*F((-1)**(m-1),m*m*a(n,m)))
    return c
def T(n):
    return sum(F((-1)**(k-j)*a(n,k), j*j*a(n,j)) for k in range(1,n+1) for j in range(1,k+1))
ok=True; Vprev=F(0); cprev=[F(0)]
for n in range(1,N+1):
    c=cvec(n)
    s1=all((-1)**k*(a(n,k)+a(n-1,k))==G(n,k+1)-G(n,k) for k in range(n+1))
    s2=all(c[k]-cprev[k]==e(n,k) for k in range(n))
    V=sum((-1)**k*a(n,k)*c[k] for k in range(n+1))
    s3=(V+Vprev==F((-1)**n,n*n)) and (V==(-1)**n*H2(n))
    t=T(n) if n<=40 else None
    s4=(t is None) or (t==2*A(n)-(-1)**n*V)
    s5=(t is None) or (t==sum(F(2*(-1)**(i-1)-1,i*i) for i in range(1,n+1))==H2(n)-H2(n//2))
    ok &= s1 and s2 and s3 and s4 and s5
    print(n, s1, s2, s3, s4 if t is not None else '-', s5 if t is not None else '-')
    Vprev, cprev = V, c
print("ALL OK" if ok else "FAILURE", "(steps (i)-(iii) for n<=%d, direct double sum T(n) for n<=40)" % N)
