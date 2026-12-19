import sys; sys.path.insert(0,'.')
from orbit2 import *
def toP(d,allidx):
    v=defaultdict(int)
    for k,c in d.items():
        if isinstance(c,tuple): cc=gq(*c)
        else: cc=gq(c)
        v[allidx[k]]=(v[allidx[k]]+cc)%P
    return {j:c for j,c in v.items() if c}
def A4_check(pm):
    S,allidx,spaces=build_all(pm, extra_rels=landen_rels(pm))
    d=defaultdict(Fraction)
    for e in (1,3): d[((2,e),(1,0))]+=2; d[((3,e),)]+=2
    d[((2,0),(1,0))]-=Fraction(29,24)
    # + chiE q = (zeta(2;i)+zeta(2;-i)) * (-zeta(1;-1)/2)
    for e in (1,3):
        for k,c in prodw([((2,e),),((1,2),)]).items(): d[k]+=Fraction(-1,2)*c
    for k,c in prodw([((1,2),)]*3).items(): d[k]-=Fraction(1,6)*Fraction(-1,8)*c
    d[('L3','(1+i)/2')]+=4; d[('L3','(1-i)/2')]+=4
    return not S.reduce(toP(d,allidx))
for pm in (1,3): print(pm,'A4 formula proved by current relations:',A4_check(pm))
