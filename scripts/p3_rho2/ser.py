"""Local data at 2 for the seven big-CM series of conj:P3 (sec/cycles.tex, prop:P3Clocal):
the lattice L_2 (Eichler order of level 6, basis E11, E12, 6E21, E22) with J x = S1 x S2 / CC, the forms
q1 = det = tr Q_alpha, q2 = tr(sqrt d Q_alpha) as integer Gram matrices (q = v^T M v / 2), alpha = Q_alpha(1),
and the neighbour lattice O_E in (E_2, alpha*varpi*N_{E/F})."""
import numpy as np, cmath
from fractions import Fraction as Fr
FORM={'-1/12':(2,-2,1),'1/100':(2,0,1),'-1/108':(6,-6,5),'1/324':(6,0,5),'-1/2700':(6,-6,11),
      '-1/24300':(6,-6,17),'1/39204':(6,0,17)}
def v2(x):
    x=Fr(x)
    if x==0: return 10**9
    n,d,k=x.numerator,x.denominator,0
    while n%2==0: n//=2;k+=1
    while d%2==0: d//=2;k-=1
    return k
class Fq:
    def __init__(s,a,b,d): s.a=Fr(a); s.b=Fr(b); s.d=d
    def __add__(x,y): return Fq(x.a+y.a,x.b+y.b,x.d)
    def __sub__(x,y): return Fq(x.a-y.a,x.b-y.b,x.d)
    def __mul__(x,y):
        if not isinstance(y,Fq): y=Fq(y,0,x.d)
        return Fq(x.a*y.a+x.d*x.b*y.b,x.a*y.b+x.b*y.a,x.d)
    def tr(x): return 2*x.a
    def N(x): return x.a*x.a-x.d*x.b*x.b
    def ordF(x): return v2(x.N())
def data(z):
    A,B,C=FORM[z]
    S1=np.array([[B,2*C],[-2*A,-B]],dtype=object); S2=np.array([[-3,2],[-6,3]],dtype=object)
    Dd=B*B-4*A*C
    tau=(-B+cmath.sqrt(Dd))/(2*A); l1=-(2*A*tau+B); l2=1j*3**0.5
    # d_F = (B^2-4AC)(-3)/(4 CC^2) ; J^2 = S1^2 S2^2/CC^2 = (Dd)(-3)/CC^2
    from sympy import factorint
    for CC in (6,2):
        dF=Fr(Dd*(-3),CC*CC)
        if dF.denominator==1 and dF>1 and all(e==1 for e in factorint(int(dF)).values()): break
    d=int(dF)
    E=[np.array(m,dtype=object) for m in ([[1,0],[0,0]],[[0,1],[0,0]],[[0,0],[6,0]],[[0,0],[0,1]])]
    coords=lambda M:[Fr(M[0][0]),Fr(M[0][1]),Fr(M[1][0])/6,Fr(M[1][1])]
    J=np.array([[None]*4 for _ in range(4)],dtype=object)
    for j,e in enumerate(E):
        Je=S1.dot(e).dot(S2); c=coords([[Fr(Je[i][k])/CC for k in range(2)] for i in range(2)])
        for i in range(4): J[i][j]=c[i]
    assert (J.dot(J)==d*np.eye(4,dtype=int)).all()
    G6=np.array([[0,0,0,1],[0,0,-6,0],[0,-6,0,0],[1,0,0,0]],dtype=object)
    M1=G6; M2=G6.dot(J)
    assert all(Fr(x).denominator==1 for x in M2.flatten()), 'q2 not integral'
    one=np.array([1,0,0,1],dtype=object)
    alpha=Fq(Fr(one.dot(G6).dot(one),4),Fr(J.dot(one).dot(G6).dot(one),4*d),d)
    od=v2(d); delta=2 if od==0 else 3
    Dpar=(alpha.ordF()+1)%2            # D = {ord_F lambda of the other parity than alpha}
    varpi=Fq(1,1,d) if d%2 else Fq(0,1,d)
    return dict(z=z,d=d,od=od,delta=delta,CC=CC,J=J,M1=[[int(x) for x in r] for r in M1],
                M2=[[int(x) for x in r] for r in M2],alpha=alpha,Dpar=Dpar,varpi=varpi,S1=S1,S2=S2)
def neighbour(D,basis=None):
    d=D['d']; c=D['alpha']*D['varpi']; sq=Fq(0,1,d)
    std=[(Fq(1,0,d),Fq(0,0,d)),(Fq(0,1,d),Fq(0,0,d)),(Fq(0,0,d),Fq(1,0,d)),(Fq(0,0,d),Fq(0,1,d))]
    if basis is None: basis=np.eye(4,dtype=int).tolist()
    vecs=[]
    for co in basis:
        x=Fq(0,0,d); y=Fq(0,0,d)
        for k,cf in enumerate(co): x=x+std[k][0]*Fr(cf); y=y+std[k][1]*Fr(cf)
        vecs.append((x,y))
    Q=lambda e: c*(e[0]*e[0]-e[0]*e[1]+e[1]*e[1])
    add=lambda e,f:(e[0]+f[0],e[1]+f[1])
    M1=[[None]*4 for _ in range(4)]; M2=[[None]*4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            if i==j: q=Q(vecs[i]); M1[i][i]=2*q.tr(); M2[i][i]=2*(sq*q).tr()
            else:
                b=Q(add(vecs[i],vecs[j]))-Q(vecs[i])-Q(vecs[j]); M1[i][j]=b.tr(); M2[i][j]=(sq*b).tr()
    return M1,M2
if __name__=='__main__':
    for z in FORM:
        D=data(z); A,B=neighbour(D)
        integ=all(Fr(x).denominator==1 for r in A+B for x in r)
        print(z,'d_F',D['d'],'CC',D['CC'],'alpha',D['alpha'].a,D['alpha'].b,'ordF alpha',D['alpha'].ordF(),'Dpar',D['Dpar'],'neighbour integral',integ)
