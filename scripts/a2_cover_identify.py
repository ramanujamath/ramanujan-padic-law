# Usage: python3 scripts/a2_cover_identify.py M "[lambda]" "[(name, group, conjugator), ...]"
# Tests whether B^-1 G B lies in the discriminant kernel of L0 = Z lambda + lambda^perp (same index => equal).
# 1/10404: 72 "[-114,-5,-16]" "[('G0(1728)',Gamma0(1728),[[1,0],[0,3]])]"
# -1/396: 33 "[-38,-5,-22]" "[('H',GammaH(363,[x for x in range(1,363) if gcd(x,363)==1 and x%11 in (1,10)]),[[1,0],[0,1]])]"
from sage.all import *
import sys
M=sys.argv[1]; lam=sys.argv[2]; CANDS=sys.argv[3]
src=open(__import__('os').path.join(__import__('os').path.dirname(__file__),'a2_cover_group.py')).read().split("from collections import deque")[0]
sys.argv=['x',M,lam]
exec(src)
k0=canon(identity_matrix(ZZ,2))
def test(G,Bm):
    Bq=matrix(QQ,Bm)
    for h in G.generators():
        g=Bq.inverse()*matrix(QQ,2,2,list(h.matrix().list()))*Bq
        if not all(x in ZZ for x in g.list()) or canon(g.change_ring(ZZ))!=k0: return False
    return True
cands=eval(CANDS)
for name,G,Bm in cands:
    print(name, Bm, G.index(), test(G,Bm), flush=True)
