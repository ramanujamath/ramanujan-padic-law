# L8 version (2026-12-29): torsion of H^1(G', Lambda^q V) and H_0(G', Lambda^q V), V = Z^2+Z^2, G' = Gamma(5) cap Gamma0(8) (free).
# For the integral chain of cor:L8yall. Run: sage -python l8_kuga_sato_torsion.py
from sage.all import *
import itertools
N5,N8=5,8
def key(g):
    a,b,c,d=[ZZ(x) for x in g.list()]
    m5=tuple(x%5 for x in (a,b,c,d))
    cc,dd=c%8,d%8
    reps=sorted(((u*cc)%8,(u*dd)%8) for u in (1,3,5,7))
    return (m5,reps[0])
S=matrix(ZZ,[[0,-1],[1,0]]); T=matrix(ZZ,[[1,1],[0,1]])
from collections import deque
start=identity_matrix(ZZ,2); seen={key(start):0}; reps=[start]; q=deque([start])
while q:
    g=q.popleft()
    for h in (S,T):
        gh=g*h; k=key(gh)
        if k not in seen: seen[k]=len(reps); reps.append(gh); q.append(gh)
n=len(reps); print('index in SL2(Z):',n)
perm=lambda h:[seen[key(g*h)] for g in reps]
ST=S*T
G=ArithmeticSubgroup_Permutation(S2=[i+1 for i in perm(S)], S3=[i+1 for i in perm(ST)])
print('genus',G.genus(),'cusps',G.ncusps(),'is_odd',G.is_odd())
gens=FareySymbol(G).generators()
gens=[matrix(ZZ,2,2,list(g.matrix().list())) if hasattr(g,'matrix') else matrix(ZZ,g) for g in gens]
gens=[g if key(g)==key(start) else -g for g in gens]
for g in gens: assert key(g)==key(start), g
print('free rank expected', 1+n//12)
print('number of generators',len(gens))
def rho(g):
    A=g.inverse().transpose(); return block_diagonal_matrix(A,A)
def ext(Mat,q):
    idx=list(itertools.combinations(range(4),q))
    return matrix(ZZ,len(idx),len(idx),lambda i,j: Mat.matrix_from_rows_and_columns(list(idx[i]),list(idx[j])).det())
print('cusp widths',sorted(G.cusp_widths()))
for qq in range(0,5):
    Ms=[ext(rho(g),qq) for g in gens]; m=Ms[0].nrows(); I=identity_matrix(ZZ,m)
    D=block_matrix([[M-I] for M in Ms])      # L -> L^r : H^1 = coker
    A=block_matrix([[M-I for M in Ms]])      # L^r -> L : H_0 = coker
    e1=[x for x in D.elementary_divisors() if x not in (0,1)]
    e0=[x for x in A.elementary_divisors() if x not in (0,1)]
    print('q =',qq,'| H^1 torsion',e1,'| H_0 free rank',m-A.rank(),'torsion',e0,flush=True)
