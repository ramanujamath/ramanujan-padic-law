import sys; sys.path.insert(0,'.')
from gu import *
from orbitcheck import relcheck
def mt10_rels(pm):
    zp,inv,om=pts(pm); R=[]
    for z,e in (('i',1),('-i',3)):
        d={((1,e),(1,0),(1,0)):1}
        for k,v in sym('L3',om[z]).items(): d[k]=(d.get(k,0)-v)%P
        R.append(d)
    return R
if __name__=='__main__':
    for pm in (1,3):
        for p in [q for q in [13,17,11,19] if q%4==pm]: print('check',p,[relcheck(r,p) for r in mt10_rels(pm)])
        S,allidx,spaces=build_all(pm, extra_rels=landen_rels(pm)+[toPrel(d) for d in gu_rels(pm)]+mt10_rels(pm))
        print('pclass',pm,'free',len(allidx)-len(S.rows))
        t=target({k:allidx[k] for k in allidx if not (isinstance(k,tuple) and isinstance(k[0],str))})
        print(' (C) in span:', not S.reduce(t), flush=True)
