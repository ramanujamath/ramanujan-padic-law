# gcd of #J_0(192)(F_p) = det(p+1-T_p | S_2(Gamma0(192))) over primes p = 1 mod 192 (split completely in Q(zeta_192))
from sage.all import *
N=192
S=ModularSymbols(N,2,sign=1).cuspidal_submodule()
print('dim S_2 =',S.dimension())
g=0; ps=[]
p=1
while len(ps)<6:
    p+=N
    if not is_prime(p): continue
    T=S.hecke_matrix(p)
    v=(p+1-T).det()
    ps.append(p); g=gcd(g,v)
    print(p, factor(v), ' running gcd', factor(g), flush=True)
print('bound: #J0(192)(Q(zeta_192))_tors divides', factor(g))
