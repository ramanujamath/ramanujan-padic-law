import sys; sys.path.insert(0,'.')
from padic import *
def run(pm, iters=3, verbose=True):
    rels=build_rels(pm)
    S=Span()
    # register order: eps^2 * weight-3 level-4 atoms, then eps^2 * weight-2 atoms, then rest
    for z in all_zeta(3): S.idx((zeta_atom(z),2))
    w2atoms=[zeta_atom(z) for z in all_zeta(2)]+[('Q2',),('E',)]+[('Z',e) for e in range(4)]
    for a in w2atoms: S.idx((a,2))
    nlow=len(list(all_zeta(3))); nw2=len(w2atoms)
    def addrel(v):
        for m in range(3):
            sv=shift(v,m)
            if sv: S.add(S.tovec(sv))
    for r in rels: addrel(r.vec())
    for it in range(iters):
        # extract weight-2 mod-p relations: rows whose support lies in eps^2*w2 block (indices < nlow+nw2) but pivot >= nlow
        inv={v:k for k,v in S.order.items()}
        new=0
        for j,row in list(S.rows.items()):
            if nlow<=j<nlow+nw2 and all(k<nlow+nw2 for k in row):
                # weight-2 part only? (weight-3 entries could appear; skip those rows)
                if any(k<nlow for k in row): continue
                # multiply by Q : Q*Y atoms
                v={}
                for k,c in row.items():
                    a,e=inv[k]
                    if a[0]=='X': b=('QX',a[1])
                    elif a[0]=='Q2': b=('Q3',)
                    elif a[0]=='E': b=('QE',)
                    elif a[0]=='Z': b=('QZ',a[1])
                    v[(b,2)]=(v.get((b,2),0)+c)%P
                if S.add(S.tovec(v)): new+=1
        if verbose: print(' iteration',it,'new Q-products relations',new)
        if not new: break
    free=[k for k,j in S.order.items() if j<nlow and j not in S.rows]
    t=target_T().vec()
    red=S.reduce(S.tovec(t))
    return free, not red, S
if __name__=='__main__':
    for pm in (1,3):
        free,ok,S=run(pm)
        print('pclass',pm,'level-4 weight-3 quotient dim:',len(free),' (C) proved:',ok,flush=True)
