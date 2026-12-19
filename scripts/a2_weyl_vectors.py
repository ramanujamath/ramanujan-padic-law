# Run from the repo root with SageMath (passagemath) and WeilRep.
from sage.all import *
import sys, resource
resource.setrlimit(resource.RLIMIT_AS,(12*10**9,12*10**9))
sys.path.insert(0,'weilrep')  # clone of https://github.com/btw-47/weilrep
from weilrep import *
Fw=load('data/anomalous/Fw_-8_21.sobj')
w=Fw.weilrep(); S=w.gram_matrix()
res=[]
for cu in Gamma0(192).cusps():
    a,c=(cu.numerator(),cu.denominator()) if cu!=Infinity else (1,0)
    z=vector(QQ,[24*a*a, a*c, QQ(c*c)/8])
    z=z*z.denominator(); z=z/gcd(list(z)); z=vector(ZZ,z)
    assert z*S*z==0
    Sz=S*z
    D,U,V=matrix(ZZ,[Sz]).smith_form()
    N=D[0,0]
    y=U[0,0]*V.column(0)
    z2=N*y-(y*S*y/2)*z if (y*S*y)%2==0 else 2*N*y-(y*S*y)*z
    z2=vector(ZZ,z2/gcd(list(z2)))
    # ensure (z,z2) positive
    if z*S*z2<0: z2=-z2
    k=matrix(ZZ,[S*z,S*z2]).right_kernel().basis()[0]
    B=matrix(ZZ,[z,k,z2]).transpose()
    if abs(B.det())!=1:
        res.append((cu,'basis not unimodular',B.det())); print(res[-1],flush=True); continue
    SB=B.transpose()*S*B
    XB=Fw.conjugate(B, w=WeilRep(SB))
    NN=SB[0,2]
    XK=XB.reduce_lattice(z=vector([1,0,0]), z_prime=vector([0,0,QQ(1)/NN]))
    try:
        rho=XK.weyl_vector()
    except Exception as e:
        rho=('err',str(e)[:80])
    res.append((cu, NN, SB[1,1], rho)); print(res[-1],flush=True)
save(res,'data/anomalous/weyl_all_-8_21.sobj')
