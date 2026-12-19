import sys; sys.path.insert(0,'.')
from exact import *
def run(pm, use=('6','8','10','phi','rev')):
    zp,inv,om=pts(pm); s=1 if pm==1 else -1
    L1={'i':G(Fr(-1,2),Fr(s,2)),'-i':G(Fr(-1,2),Fr(-s,2))}
    L1['1-i']=L1['i']; L1['1+i']=L1['-i']; L1['(1+i)/2']=G(Fr(1,2)); L1['(1-i)/2']=G(Fr(1,2))
    Q2={k:gm(G(Fr(1,4)),v) for k,v in prodw([((1,2),)]*2).items()}   # q^2
    def L2(z):
        if z in ('i','-i'): return {((2,EIDX[z]),):G1}
        if z in ('1','0'): return {}
        if z=='-1': return {((2,2),):G1}
        return {('L2',z):G1}
    R=[]
    R.append(lin((G1,{('L2','2'):G1}),(G1,Q2)))
    R.append(lin((G1,{('L2','1/2'):G1}),(G(Fr(1,2)),Q2)))
    if 'rev' in use:
        for z in zp: R.append(lin((G1,L2(z)),(gneg(zp[z]),L2(inv[z]))))
    for x in zp:
        xp=zp[x]; omx=ga(G1,gneg(xp))
        if '6' in use: R.append(lin((G1,L2(x)),(G(-1),L2(om[x])),(gneg(xp),L2(om[inv[x]]))))
        if '8' in use: R.append(lin((gm(G(Fr(1,2)),gm(L1[x],L1[x])),Q2),(xp,L2(x)),(omx,L2(om[x]))))
    if '10' in use:
        for z,e in (('i',1),('-i',3)): R.append(lin((G1,{((1,e),(1,0)):G1}),(G1,L2(om[z]))))
    if 'phi' in use:
        Lq={'-1':G(-2),'i':L1['i'],'-i':L1['-i']}
        cname={'-1':None,'i':'(1-i)/2','-i':'(1+i)/2'}
        for yn,ye in (('-1',2),('i',1),('-i',3)):
            y=IPOW[ye]; yp=IPOW[(ye*pm)%4]
            for xn,xe in (('1',0),('-1',2),('i',1),('-i',3)):
                # point c(1-x)
                c=gm(y,inv_g(ga(y,G(-1))))
                pt=gm(c,ga(G1,gneg(IPOW[xe])))
                ptn=name_of(pt); cn=name_of(c)
                d=lin((G1,{((1,xe),(1,ye)):G1}),(yp,L2(om_name(xn))),(gneg(ga(yp,G(-1))),L2(ptn)),(ga(yp,G(-1)),L2(cn)),
                      (gneg(gm(Lq[yn],L1x(xn,L1))),Q2))
                R.append(d)
    return R
def inv_g(a):
    n=a[0]**2+a[1]**2; return (a[0]/n,-a[1]/n)
NAMES={(Fr(0),Fr(0)):'0',(Fr(1),Fr(0)):'1',(Fr(-1),Fr(0)):'-1',(Fr(0),Fr(1)):'i',(Fr(0),Fr(-1)):'-i',(Fr(1),Fr(-1)):'1-i',(Fr(1),Fr(1)):'1+i',
       (Fr(1,2),Fr(1,2)):'(1+i)/2',(Fr(1,2),Fr(-1,2)):'(1-i)/2',(Fr(1,2),Fr(0)):'1/2',(Fr(2),Fr(0)):'2'}
def name_of(a): return NAMES[(Fr(a[0]),Fr(a[1]))]
def om_name(xn): return {'1':'0','-1':'2','i':'1-i','-i':'1+i'}[xn]
def L1x(xn,L1): return {'1':G(0),'-1':G(-2),'i':L1['i'],'-i':L1['-i']}[xn]
