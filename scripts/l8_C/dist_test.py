import sys; sys.path.insert(0,'.')
from dist import *
import io,contextlib
def w3_from(R):
    out=list(R[3])
    for w1 in (1,2):
        for r in R[w1]:
            for v in all_zeta(3-w1):
                d={}
                for k,c in r.items():
                    for ww,cc in stuffle(k,v).items(): addrel(d,ww,gm(c,G(cc)))
                if d: out.append(d)
    return out
for pm in (1,3):
    with contextlib.redirect_stdout(io.StringIO()): S,allidx=build_full(pm)
    nold=len(allidx); free0=nold-len(S.rows)
    D=w3_from(dist_rels(pm))
    for r in D: S.add({allidx[k]:toP(c) for k,c in r.items() if toP(c)})
    t=target({k:allidx[k] for k in allidx if not (isinstance(k,tuple) and k and isinstance(k[0],str))})
    print(pm,'free',free0,'->',nold-len(S.rows),' (C) in span:',not S.reduce(t),flush=True)
