import sys; sys.path.insert(0,'.')
from two import *
import orbit
from final2 import mt10_rels
def build_full(pm, use=('landen','gu','mt10','R','M8')):
    extra=[]
    if 'landen' in use: extra+=landen_rels(pm)
    if 'gu' in use: extra+=[toPrel(d) for d in gu_rels(pm)]
    if 'mt10' in use: extra+=mt10_rels(pm)
    if 'R' in use: extra+=[toPrel(d) for d in R_rels(pm)]
    if 'M8' in use: extra+=[toPrel(d) for d in M8_rels(pm)]
    # collect new outside keys
    std_extra(pm); EXTRA.setdefault((3,pm),[]).extend(frac_rel_to_P(r) for r in halfrange_rels())
    import io,contextlib
    f=io.StringIO()
    with contextlib.redirect_stdout(f): spaces,idxs=build(pm)
    words,idx=idxs[3]; allidx=dict(idx)
    keys=set()
    for r in extra+orbit_rels(pm): keys|=set(k for k in r if isinstance(k,tuple) and isinstance(k[0],str))
    for k in sorted(keys,key=str): allidx[k]=len(allidx)
    S=Space(len(allidx))
    for piv,row in spaces[3].rows.items(): S.add(row)
    for r in orbit_rels(pm)+extra: S.add({allidx[k]:v for k,v in r.items()})
    return S,allidx
if __name__=='__main__':
    for pm in (1,3):
        S,allidx=build_full(pm)
        inv={v:k for k,v in allidx.items()}
        free=[inv[j] for j in range(len(allidx)) if j not in S.rows]
        print('pclass',pm,'symbols',len(allidx),'free',len(free),free)
        t=target({k:allidx[k] for k in allidx if not (isinstance(k,tuple) and isinstance(k[0],str))})
        print(' (C) in span:', not S.reduce(t), flush=True)
