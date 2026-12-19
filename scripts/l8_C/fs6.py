import sys; sys.path.insert(0,'.')
from fs3 import *
def inspan(A,tg,p,nmon=2):
    xs,names,M=columns(p,A,nmon)
    av=evalrat(sp.sympify(tg[0]),xs,p); bv=evalrat(sp.sympify(tg[1]),xs,p); t=Zv(av,bv,p)
    # add constant columns explicitly (B col exists); q^3 col is dependent; fine
    r0=flint.nmod_mat(M.tolist(),p).rank(); r1=flint.nmod_mat(np.column_stack([M,t]).tolist(),p).rank()
    return r0==r1
gens=[x,1-x,1+x,sp.Integer(2)]
A=sorted([a for a in sunit_args(gens) if not a.is_number],key=str)
tg=(x,-1); p=1009
print('full nmon2',inspan(A,tg,p))
cur=list(A)
for f in sorted(A,key=lambda e:-len(str(e))):
    trial=[g for g in cur if g!=f]
    if inspan(trial,tg,p): cur=trial; print('drop',f,len(cur),flush=True)
print('minimal args',cur)
print('check other prime',inspan(cur,tg,1013))
