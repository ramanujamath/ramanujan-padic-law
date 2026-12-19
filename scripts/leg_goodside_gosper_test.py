"""Round 23 (agent-M): test whether the partial tails tau_k = sum_{i=k}^{k3-1}(18+162i) g_i (-1/8640)^i (Leg54 good side at 1/8748)
have a Gosper form tau_k == R(k) g_k w0^k mod p with R of degree <= 2 over degree <= 2. Rank 6 = no such R. Result: none for 101 <= p < 140."""
# test: tau_k = sum_{i=k}^{k3-1} (al+be i) g_i w^i  ==  R(k) g_k w^k mod p, R rational deg<=d?
from fractions import Fraction as Fr
from sympy import Matrix, primerange
def md(x,p): x=Fr(x); return x.numerator*pow(x.denominator,-1,p)%p
al,be,w=18,162,Fr(-1,8640)
for p in primerange(101,140):
    k3=p//3+1
    g=[1]
    for k in range(1,k3): g.append(g[-1]*md(Fr(6*(2*k-1)*(3*k-1)*(3*k-2),k**3),p)%p)
    W=md(w,p)
    t=[0]*(k3+1)
    for k in range(k3-1,-1,-1): t[k]=(t[k+1]+(al+be*k)*g[k]*pow(W,k,p))%p
    u=[t[k]*pow(g[k]*pow(W,k,p),-1,p)%p for k in range(k3)]
    # fit u(k)*(b0+b1k+b2k^2) = a0+a1k+a2k^2 mod p on k=1..k3-1
    rows=[[1,k,k*k,(-u[k])%p,(-u[k]*k)%p,(-u[k]*k*k)%p] for k in range(1,k3)]
    M=Matrix(rows)
    ns=M.nullspace(iszerofunc=lambda x: x%p==0) if False else None
    # rank mod p via sympy
    from sympy import GF
    from sympy.polys.matrices import DomainMatrix
    dm=DomainMatrix.from_list_sympy(len(rows),6,rows).convert_to(GF(p))
    print(p,'rank',dm.rank(),'of 6 (rank<6 means a deg-2/2 Gosper form exists)')
