# Run from the repo root with SageMath (passagemath) and WeilRep.
from sage.all import *
import sys, itertools
sys.path.insert(0,'weilrep')  # clone of https://github.com/btw-47/weilrep
from weilrep import *
from weilrep.weilrep_modular_forms_class import WeilRepModularForm
PREC=QQ(sys.argv[1]) if len(sys.argv)>1 else QQ(6)
src=open('scripts/a2_F0_lift.py').read()
pre=src.split("# push forward:")[0]
pre=pre.replace("Dl=int(sys.argv[1]); d1=int(sys.argv[2]); lam=vector(QQ,eval(sys.argv[3])); PREC=QQ(sys.argv[4]) if len(sys.argv)>4 else QQ(4)","Dl=-8; d1=21; lam=vector(QQ,[-38,-5,-16]); PREC=QQ('%s')"%PREC)
exec(pre)
w=WeilRep(matrix([[-48]]))+II(8)
S=w.gram_matrix()
def wkey(v): return (fm(v[0]), fm(v[1]), fm(v[2]/8))
comp={}
for (mu,y),cs in F.items():
    v=QQ(mu)/(2*A)*lam+nu_vec(y)
    k=wkey(v); assert k not in comp; comp[k]=cs
print('components',len(comp),flush=True)
R=PowerSeriesRing(QQ,'q'); q=R.gen()
X=[]
for g in w.ds():
    gk=tuple(fm(x) for x in g)
    Qg=(vector(QQ,g)*S*vector(QQ,g))/2
    off=fm(-Qg)-4
    cs=comp.get(gk,{})
    assert all((e-off) in ZZ for e in cs), (g,cs)
    ser=sum((c*q**ZZ(e-off) for e,c in cs.items()), R(0))
    X.append([g, off, ser.add_bigoh(ZZ(floor(PREC-off)))])
Fw=WeilRepModularForm(QQ(1)/2, S, X, weilrep=w)
save(Fw,'data/anomalous/Fw_-8_21.sobj')
print('valuation',Fw.valuation(),'precision',Fw.precision(),flush=True)
rho=Fw.weyl_vector(); print('Weyl vector at default cusp:',rho,flush=True)
