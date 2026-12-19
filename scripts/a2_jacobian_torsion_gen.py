# Usage: python3 scripts/a2_jacobian_torsion_gen.py N mod K [H-residues mod 11 or none]
# gcd of #J(F_p) = det(p+1-T_p | S_2) over the first K primes p = 1 mod `mod`, for X_0(N) or, with "H11", X_0(N) cap X_1(11).
from sage.all import *
import sys, time
N=int(sys.argv[1]); mod=int(sys.argv[2]); K=int(sys.argv[3]); H=sys.argv[4] if len(sys.argv)>4 else None
G=GammaH(N,[x for x in range(1,N) if gcd(x,N)==1 and x%11 in (1,10)]) if H=='H11' else Gamma0(N)
S=ModularSymbols(G,2,sign=1).cuspidal_submodule(); print(G,'genus',G.genus(),'dim S_2 =',S.dimension(),flush=True)
g=0;c=0;p=1
while c<K:
    p+=mod
    if not is_prime(p) or N%p==0: continue
    v=(p+1-S.hecke_matrix(p)).det(); g=gcd(g,v); c+=1
    print(p,factor(v),'| gcd',factor(g),flush=True)
print('bound: torsion over Q(zeta_%d) divides'%mod,factor(g))
