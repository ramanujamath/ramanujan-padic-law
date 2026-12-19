import os
os.environ.setdefault('ELEV','2')
from p2t import *
import p2base as _P
EL=_P.e
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form
CCe=[fromcls((i,j),Db) for i in range(2**EL) for j in range(2**EL)]
Itab={}
for ci,c in enumerate(CCe):
    for nu in NU:
        Itab[(ci,nucls(nu))]=I_e(nu,c)
def Flhs(v0,ci,k):
    a,b,nu=act0(k,v0)
    if v2(b)<EL: return Fr(0)
    return Fr(1,2**EL)*Itab[(ci,nucls(nu))]
cands=[(v0,ci) for v0 in V0 for ci in range(len(CCe))]
A=sp.Matrix([[Flhs(v0,ci,k) for (v0,ci) in cands] for k in reps])
rk=A.rank()
den=sp.ilcm(*[sp.fraction(x)[1] for x in A if x!=0])
Ap=(A*den).applyfunc(sp.Integer)
H=hermite_normal_form(Ap)
H=H[:, [j for j in range(H.shape[1]) if any(H[i,j]!=0 for i in range(H.shape[0]))]]
print("m",M,"reps",len(reps),"rank",rk,"lattice cols",H.shape[1])
LLmu=list(itertools.product(range(2),repeat=2))
allden=[]
for st in LLmu:
    tv=[complex(CONST)*target(st,k) for k in reps]
    for part,f in (("re",lambda z:z.real),("im",lambda z:z.imag)):
        vals=[sp.nsimplify(round(f(z),10),rational=True) for z in tv]
        if all(v==0 for v in vals): allden.append(1); continue
        t=sp.Matrix(vals)*den
        # solve H y = t over Q (H square if full rank)
        if H.shape[0]==H.shape[1]:
            y=H.LUsolve(t)
        else:
            sol,params=H.gauss_jordan_solve(t); y=sol.subs({p:0 for p in params})
        # check consistency
        assert (H*y-t).applyfunc(sp.simplify)==sp.zeros(H.shape[0],1), "target not in span"
        d=sp.ilcm(*[sp.fraction(sp.nsimplify(x))[1] for x in y]) if any(y) else 1
        allden.append(d)
        print(" mu",st,part,"denominator over the integral lattice:",d)
print("SER",SER,"max denominator",max(allden))
