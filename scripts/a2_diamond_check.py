# Usage: python3 scripts/a2_diamond_check.py -11 12 "[-38,-5,-22]" 4 "[[[2,-1],[363,-181]]]"  (run from the repo root)
# Tests whether elements of Gamma0(N) outside the discriminant kernel preserve F (they do not for Delta = -11).
# Is F invariant under Gamma0(N)/Gamma_{L0} acting on L0'/L0?  (then Psi is modular for Gamma0(N) with a character)
from sage.all import *
import sys
Dl_=int(sys.argv[1]); d1_=int(sys.argv[2]); lam_=sys.argv[3]; PREC_=QQ(sys.argv[4]); GENS_=eval(sys.argv[5])
src=open('scripts/a2_lift_M.py').read().split("# push forward:")[0]
src=src.replace("Dl=int(sys.argv[1]); d1=int(sys.argv[2]); lam=vector(QQ,eval(sys.argv[3])); PREC=QQ(sys.argv[4]) if len(sys.argv)>4 else QQ(4)",
  "Dl=%d; d1=%d; lam=vector(QQ,%s); PREC=QQ('%s')"%(Dl_,d1_,lam_,PREC_))
exec(src)
B0=matrix(QQ,[lam,u1,u2])
def key(v):
    c=B0.solve_left(v); return tuple(x-floor(x) for x in c)
comp={}
vec={}
for (mu,y),cs in F.items():
    v=QQ(mu)/(2*A)*lam+nu_vec(y); k=key(v); comp[k]=cs; vec[k]=v
def X(v): a,b,c=v; return matrix(QQ,[[b,-a/M],[c,-b]])
def unX(m): return vector(QQ,[-M*m[0,1], m[0,0], m[1,0]])
def act(g,v): g=matrix(QQ,g); return unX(g*X(v)*g.inverse())
for g in GENS_:
    bad=0; tot=0
    for k,v in vec.items():
        k2=key(act(g,v)); tot+=1
        if comp.get(k2)!=comp[k]: bad+=1
    print('g =',g,': components moved to a different series:',bad,'of',tot,flush=True)
