# Run with SageMath: python3 scripts/a2_cover_group.py 24 "[-38,-5,-16]"
# Computes the discriminant kernel of Z lambda + lambda^perp in the X_0(M) lattice as a permutation subgroup of SL2(Z).
# Discriminant kernel of L0 = Z lambda + lambda^perp inside L_M, as a subgroup of SL2(Z) given by its permutation action.
from sage.all import *
import sys
M=int(sys.argv[1]); lam=vector(QQ,eval(sys.argv[2])); CAP=int(sys.argv[3]) if len(sys.argv)>3 else 400000
def X(v): a,b,c=v; return matrix(QQ,[[b,-a/M],[c,-b]])
def unX(m): return vector(QQ,[-M*m[0,1], m[0,0], m[1,0]])
def act(g,v): return unX(g*X(v)*g.inverse())
def BM(x,y): return x[0]*y[2]+x[2]*y[0]-2*M*x[1]*y[1]
K=pari.matkerint(pari.matrix(1,3,[lam[2],-2*M*lam[1],lam[0]]))
u1=vector(QQ,[K[i,0] for i in range(3)]); u2=vector(QQ,[K[i,1] for i in range(3)])
B0=matrix(QQ,[lam,u1,u2])            # rows: basis of L0
G0=matrix(QQ,[[BM(x,y) for y in B0.rows()] for x in B0.rows()])
Bd=(G0.inverse()*B0)                  # rows: dual basis of L0'
print('|L0\'/L0| =',abs(G0.det()))
DEN=2*M*abs(G0.det())*lcm([x.denominator() for x in Bd.list()])
# sanity: Gamma0(M) preserves L_M; T=[[1,1],[0,1]], S
T=matrix(ZZ,[[1,1],[0,1]]); S=matrix(ZZ,[[0,-1],[1,0]])
def canon(g):
    L=matrix(QQ,[act(g,r) for r in B0.rows()])
    W=matrix(QQ,[act(g,r) for r in Bd.rows()])
    # canonical: HNF of lattice L (rows), reduce W rows modulo L
    den=DEN
    assert all((den*x) in ZZ for x in L.list()+W.list())
    Li=(den*L).change_ring(ZZ).echelon_form()
    Lr=[r for r in Li.rows() if r!=0]
    Lm=matrix(ZZ,Lr)
    Wi=(den*W).change_ring(ZZ)
    red=[]
    for w in Wi.rows():
        w=vector(ZZ,w)
        for r in Lm.rows():
            piv=next(i for i,x in enumerate(r) if x!=0)
            q=w[piv]//r[piv]; w=w-q*r
        red.append(tuple(w))
    return (tuple(map(tuple,Lr)),tuple(red))
from collections import deque
start=identity_matrix(ZZ,2)
key0=canon(start); seen={key0:0}; reps=[start]; q=deque([start])
Sperm=[];Tperm=[]
edges={}
while q:
    g=q.popleft()
    for name,h in (('S',S),('T',T)):
        gh=h*g
        k=canon(gh)
        if k not in seen:
            seen[k]=len(reps); reps.append(gh); q.append(gh)
            if len(reps)>CAP: print('index >',CAP); sys.exit()
print('index in SL2(Z):',len(reps))
# permutations for right action on cosets g Gamma -> g h Gamma? we use left cosets of stabilizer: x -> h^{-1}? Build from canon
idx={k:i for k,i in seen.items()}
def perm(h):
    return [idx[canon(h*g)] for g in reps]
Sp=perm(S); Tp=perm(T)
from sage.modular.arithgroup.arithgroup_perm import ArithmeticSubgroup_Permutation
Sp1=[i+1 for i in Sp]; Tp1=[i+1 for i in Tp]
# L = T, R = T^t ; S2 = S, S3 = S*T ... use S2,S3 constructor
ST=[Tp[Sp[i]] for i in range(len(reps))]
n=len(reps)
SS=[Sp[Sp[i]] for i in range(n)]; S3c=[ST[ST[ST[i]]] for i in range(n)]
print('S^2 identity:',SS==list(range(n)),' (ST)^3 identity:',S3c==list(range(n)))
G=ArithmeticSubgroup_Permutation(S2=[i+1 for i in Sp], S3=[i+1 for i in ST])
print('genus',G.genus(),'cusps',G.ncusps(),'congruence',G.is_congruence(),'level',G.generalised_level())
save((reps,Sp,Tp),'data/anomalous/cover_%d.sobj'%M)
