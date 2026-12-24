from fractions import Fraction as Fr
from math import comb
phi={-1:Fr(0),0:Fr(0)}
for n in range(1,30): phi[n]=(16*(n-1)**2*phi[n-2]+(-4)**(n-1))/Fr(n*n)
ok=True
for s in range(0,14):
    o=Fr(256**s,(2*s+1)**2*comb(2*s,s)**2)*sum(Fr(comb(2*i,i)**2,16**i) for i in range(s+1))
    ok&= o==phi[2*s+1]
    if s>=1:
        e=-Fr(comb(2*s,s)**2,16)*sum(Fr(16**i,i*i*comb(2*i,i)**2) for i in range(1,s+1))
        ok&= e==phi[2*s]
print(ok)
# s_k = 1/2 C(2k,k) sum phi_n 4^{k-n} C(k,n)
def Pc(n): return 2*(2*n-1)*(12*n*n-12*n+4)
def Qc(n): return 128*(n-1)*(2*n-3)*(2*n-1)
s=[Fr(0),Fr(1)]
for k in range(2,20): s.append((Pc(k)*s[-1]-Qc(k)*s[-2])/Fr(k**3))
print(all(s[k]==Fr(1,2)*comb(2*k,k)*sum(phi[n]*4**(k-n)*comb(k,n) for n in range(1,k+1)) for k in range(1,20)))
