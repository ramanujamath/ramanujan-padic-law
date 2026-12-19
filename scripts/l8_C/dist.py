import sys; sys.path.insert(0,'.')
from run6 import *
from fcmzv import stuffle, all_zeta
IPw=[G(1),G(0,1),G(-1),G(0,-1)]
def wd(s,e): return ((s,e%4),)
def prod(ws):
    return prodw(ws)
def dist_rels(pm, weights=(1,2,3)):
    R={1:[],2:[],3:[]}
    for w in weights:
        # depth 1
        for e in range(4):
            xp=IPw[(e*pm)%4]
            c=G(Fr(2**(w-1)))
            d={}
            addrel(d,wd(w,2*e)[0:1] and ((w,(2*e)%4),),ONE)
            for k,v in {((w,e%4),):gm(c,ga(ONE,xp)), ((w,(e+2)%4),):gm(c,gsub(ONE,xp))}.items(): addrel(d,k,gneg(v))
            R[w].append(d)
        # depth 2
        for a in range(1,w):
            b=w-a
            for e1 in range(4):
                for e2 in range(4):
                    xp=IPw[(e1*pm)%4]; yp=IPw[(e2*pm)%4]; xyp=gm(xp,yp)
                    d={}
                    addrel(d,((a,(2*e1)%4),(b,(2*e2)%4)),ONE)
                    K=G(Fr(2**(a+b),4))
                    for s1 in (0,2):
                        for s2 in (0,2):
                            sg=G(1) if (s1+s2)%4==0 else G(-1)   # eps1*eps2
                            coef=gm(K,ga(ONE,gm(xyp,sg)))
                            addrel(d,((a,(e1+s1)%4),(b,(e2+s2)%4)),gneg(coef))
                    # product term 2^{a+b} x^p * 1/2(La(x)-La(-x)) * 1/2(Lb(y)+Lb(-y))
                    Kp=gm(G(Fr(2**(a+b),4)),xp)
                    for s1,c1 in ((0,1),(2,-1)):
                        for s2 in (0,2):
                            for ww,cc in prod([((a,(e1+s1)%4),),((b,(e2+s2)%4),)]).items():
                                addrel(d,ww,gneg(gm(gm(Kp,G(c1)),cc)))
                    R[w].append(d)
    # depth 3 weight 3 (1,1,1): skip for now
    return R
def numcheck(R,pm):
    from fcmzv import zval
    for w in R:
        for r in R[w]:
            for p in primes_of(pm,13,2):
                tot=(0,0)
                for k,c in r.items():
                    t=gmul(gnum(c,p),zval(k,p),p); tot=((tot[0]+t[0])%p,(tot[1]+t[1])%p)
                if tot!=(0,0): return False
    return True
if __name__=='__main__':
    for pm in (1,3):
        R=dist_rels(pm)
        print(pm,'dist numcheck',numcheck(R,pm),flush=True)
