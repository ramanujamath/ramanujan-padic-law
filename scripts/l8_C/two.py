"""Two-variable dualities: Phi(x,y) identity integrated (R(x,y) formula) and MT(8) integrated, y in {-1,i,-i}."""
import sys; sys.path.insert(0,'.')
from gu import *
from math import comb
from fcmzv import gmul, zval
GQ=lambda a,b=0:(Fraction(a),Fraction(b))
def gmulq(a,b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def gaddq(a,b): return (a[0]+b[0],a[1]+b[1])
def ginvq(a):
    n=a[0]**2+a[1]**2; return (a[0]/n,-a[1]/n)
def gpowp(a,pm):
    """a^p mod p for Gaussian rational a: Frobenius = identity on rationals, i^p = i^{pm}"""
    return a if pm==1 else (a[0],-a[1])
Y={'-1':GQ(-1),'i':GQ(0,1),'-i':GQ(0,-1)}
MU={'1':(GQ(1),0),'-1':(GQ(-1),2),'i':(GQ(0,1),1),'-i':(GQ(0,-1),3)}
def cof(y): return gmulq(y, ginvq(gaddq(y,GQ(-1))))
def ckey(c): return (str(c[0]),str(c[1]))
# numeric values
def gnum(a,p): return (a[0].numerator*pow(a[0].denominator,-1,p)%p, a[1].numerator*pow(a[1].denominator,-1,p)%p)
def Uc_val(c,x,p):
    inv=[0]+[pow(k,-1,p) for k in range(1,p)]
    cc=gnum(c,p); co=[(0,0)]*p
    # sum_k (c(1-t))^k/k^2 = sum_k c^k/k^2 sum_n binom(k,n)(-t)^n
    ck=(1,0)
    for k in range(1,p):
        ck=gmul(ck,cc,p); w=gs_=(ck[0]*inv[k]*inv[k]%p, ck[1]*inv[k]*inv[k]%p)
        for n in range(1,k+1):
            f=comb(k,n)*(-1)**n % p
            co[n]=((co[n][0]+f*w[0])%p,(co[n][1]+f*w[1])%p)
    xx=gnum(x,p); xn=(1,0); tot=(0,0)
    for n in range(1,p):
        xn=gmul(xn,xx,p); t=gmul(xn,(co[n][0]*inv[n]%p,co[n][1]*inv[n]%p),p); tot=((tot[0]+t[0])%p,(tot[1]+t[1])%p)
    return tot
def T12_val(z,p):
    inv=[0]+[pow(k,-1,p) for k in range(1,p)]; x=gnum(z,p); xk=(1,0); tot=(0,0); H2=0
    for k in range(1,p):
        xk=gmul(xk,x,p); c=inv[k]*H2%p; tot=((tot[0]+xk[0]*c)%p,(tot[1]+xk[1]*c)%p); H2=(H2+inv[k]*inv[k])%p
    return tot
import gu
_old=gu.outside_val
def outside_val(key,p):
    if key[0]=='Uc': return Uc_val((Fraction(key[1][0]),Fraction(key[1][1])), MU[key[2]][0], p)
    if key==('T12','2'): return T12_val(GQ(2),p)
    return _old(key,p)
import orbitcheck; orbitcheck.outside_val=outside_val
def Z(e_list,s_list): return tuple(zip(s_list,e_list))
def T12sym(xname):
    om={'1':None,'-1':('T12','2'),'i':'1-i','-i':'1+i'}[xname]
    if om is None: return {}
    if isinstance(om,tuple): return {om:GQ(1)}
    return {k:GQ(v) for k,v in sym('T12',om).items()}
def addto(d,src,coef):
    for k,v in src.items():
        vv=v if isinstance(v,tuple) else GQ(v)
        d[k]=gaddq(d.get(k,GQ(0)),gmulq(coef,vv))
q_w={k:GQ(Fraction(-1,2)*v) for k,v in prodw([((1,2),)]).items()}  # q
def L1sym(yname,pm):
    # L1(y) as multiple of q: L1(-1)=-2q ; L1(i) = -(1-i^p)q/2 ; L1(-i) = -(1+i^p)q/2
    ip=1 if pm==1 else -1
    return {'-1':GQ(-2),'i':GQ(Fraction(-1,2),Fraction(ip,2)),'-i':GQ(Fraction(-1,2),Fraction(-ip,2))}[yname]
def R_rels(pm):
    rels=[]
    for yn,y in Y.items():
        yp=gpowp(y,pm); c=cof(y)
        for xn,(x,e) in MU.items():
            d={}
            # zeta(2,1;x,y) - [ y^p (T12(1-x)+B) + (y^p-1) U_c(x) + L1(y) L2(x) ] = 0
            ey={'-1':2,'i':1,'-i':3}[yn]
            addto(d,{((2,e),(1,ey)):1},GQ(1))
            addto(d,T12sym(xn),gmulq(GQ(-1),yp)); addto(d,{((2,0),(1,0)):1},gmulq(GQ(-1),yp))
            addto(d,{('Uc',ckey(c),xn):1},gmulq(GQ(-1),gaddq(yp,GQ(-1))))
            # L1(y) L2(x) = (coef * q) * zeta(2;x)
            addto(d,{k:v for k,v in prodw([((1,2),),((2,e),)]).items()},gmulq(GQ(-1),gmulq(L1sym(yn,pm),GQ(Fraction(-1,2)))))
            rels.append(d)
    return rels
MUNAME={(Fraction(1),Fraction(0)):'1',(Fraction(-1),Fraction(0)):'-1',(Fraction(0),Fraction(1)):'i',(Fraction(0),Fraction(-1)):'-i'}
EXP={'1':0,'-1':2,'i':1,'-i':3}
def mu_name(a): return MUNAME[(Fraction(a[0]),Fraction(a[1]))]
def E_sym(a,b,x):
    """E(a,b;x)=zeta(2,1;bx,a/b)+zeta(2,1;ax,b/a), a,b,x in mu4 (Gaussian tuples)"""
    d={}
    for (u,v) in ((b,a),(a,b)):
        outer=mu_name(gmulq(u,x)); inner=mu_name(gmulq(v,ginvq(u)))
        k=((2,EXP[outer]),(1,EXP[inner])); d[k]=gaddq(d.get(k,GQ(0)),GQ(1))
    return d
def I_sym(a,b,x,pm):
    d=dict(E_sym(a,b,x))
    f=gpowp(gmulq(gmulq(a,b),gmulq(x,x)),pm)
    addto(d,E_sym(ginvq(a),ginvq(b),ginvq(x)),gmulq(GQ(-1),f))
    return d
def M8_rels(pm):
    rels=[]
    L1c={'-1':GQ(1),'i':GQ(Fraction(1,2)),'-i':GQ(Fraction(1,2))}   # L1(c_y) in units of q
    for yn,y in Y.items():
        c=cof(y); cp=gpowp(c,pm); omc=gaddq(GQ(1),gmulq(GQ(-1),c)); omcp=gpowp(omc,pm)
        yinvn=mu_name(ginvq(y))
        for xn,(x,e) in MU.items():
            xp=gpowp(x,pm); yx=mu_name(gmulq(y,x))
            d={}
            addto(d,{('Uc',ckey(c),xn):1}, gaddq(gmulq(GQ(-1),cp),gmulq(cp,xp)))
            addto(d,{('Uc',ckey(omc),yx):1}, gaddq(gmulq(GQ(-1),gaddq(GQ(1),gmulq(GQ(-1),cp))), gmulq(GQ(-1),gmulq(cp,xp))))
            # minus 1/2 * Int(L1(c(1-t))^2)
            h=GQ(Fraction(-1,2))
            # 2 L1(c)[c^p L2(x) + (1-c)^p L2(yx)]  ; L1(c)=L1c*q, q -> zeta(1;-1)*(-1/2)
            for coefz,zn in ((cp,xn),(omcp,yx)):
                coef=gmulq(h,gmulq(GQ(2),gmulq(L1c[yn],gmulq(coefz,GQ(Fraction(-1,2))))))
                addto(d,prodw([((1,2),),((2,EXP[zn]),)]),coef)
            one=GQ(1)
            addto(d,I_sym(one,one,x,pm),gmulq(h,gmulq(cp,cp)))
            addto(d,I_sym(one,y,x,pm),gmulq(h,gmulq(GQ(2),gmulq(cp,omcp))))
            addto(d,I_sym(y,y,x,pm),gmulq(h,gmulq(omcp,omcp)))
            rels.append(d)
    return rels
