"""L8 at 1/64: search for a creative-telescoping certificate linking S = sum_k C(2k,k)^2 64^-k sum_j C(k,j)(-1/16)^j (6k+6j+1) C(2k+2j,k+j)
(the double sum of the L8 series via u_n = sum_k C(2k,k)^2 C(k,n-k)(-4)^(n-k)) to 2 * sum_k (6k+1) C(2k,k)^3 256^-k.
Ansatz: partial sums E(K) = sum_j A0(K,j) P(K,j)/Q(K,j) + C(2K,K)^3 256^-K sigma(K), P of total degree <= 3, sigma of degree <= 3,
Q in a list of six linear denominators.  Result: no solution (prints none).  Run: python3 -I scripts/l8_64_certificate_search.py"""
from fractions import Fraction as Fr
from math import comb
import sympy as sp, itertools, sys
def A0(k,j): return Fr(comb(2*k,k)**2*comb(k,j)*comb(2*k+2*j,k+j), 64**k)*Fr(-1,16)**j
def A(k,j): return A0(k,j)*(6*k+6*j+1)
def B0(k): return Fr(comb(2*k,k)**3,256**k)
NK=40
E=[Fr(0)]
for K in range(NK): E.append(E[-1]+sum(A(K,j) for j in range(K+1))-2*B0(K)*(6*K+1))
K_,J_=sp.symbols('K J')
dens={'1':lambda K,j:1,'(K+j+1)':lambda K,j:K+j+1,'(2K+2j+1)':lambda K,j:2*K+2*j+1,'(K+1)':lambda K,j:K+1,'(j+1)':lambda K,j:j+1,'(K-j+1)':lambda K,j:K-j+1}
for d in [1,2,3]:
  for dn,dfun in dens.items():
    for shift in [0,1]:   # j range 0..K+shift
      mons=[(a,b) for a in range(d+1) for b in range(d+1-a)]
      sig=list(range(d+1))
      rows=[];rhs=[]
      for K in range(1,NK):
        row=[]
        for a,b in mons:
            row.append(sum(A0(K,j)*Fr(K**a*j**b,1)/dfun(K,j) for j in range(K+1+shift) if comb(K,j)))
        for c in sig: row.append(B0(K)*K**c)
        rows.append(row); rhs.append(E[K])
      M=sp.Matrix(rows); R=sp.Matrix(rhs)
      try:
        sol,params=M.gauss_jordan_solve(R)
        if params.shape[0]==0 or True:
            sol=sol.subs({p:0 for p in params})
            print('FOUND d=',d,dn,'shift',shift, list(sol)); sys.exit()
      except ValueError: pass
print('none')
