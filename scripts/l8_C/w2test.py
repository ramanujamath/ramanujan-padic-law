import sys; sys.path.insert(0,'.')
from w2orbit import *
for pm in (1,3):
    base=relations(pm)[2]
    ip=IPOW[pm]
    r2={((1,0),(1,1)):gm(G(4),ip),((1,0),(1,2)):G(3),((1,1),(1,2)):gm(G(4),ip)}
    for use in [('6','8','10','phi','rev'),('8','10','phi','rev'),('6','10','phi','rev'),('6','8','10','rev')]:
        res=find_certificate(base+run(pm,use),r2)
        print(pm,use,'R2 proved:',res is not None)
