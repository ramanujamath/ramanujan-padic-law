# Run from the repo root with SageMath (passagemath) installed.
from sage.all import *
import sys, time
sys.path.insert(0,'weilrep')  # clone of https://github.com/btw-47/weilrep
from weilrep import *
Dl=int(sys.argv[1]); d1=int(sys.argv[2]); A=abs(Dl)
F0=load('data/anomalous/F0_%d_%d.sobj'%(Dl,d1))
GN=matrix(QQ,[[-2,-3],[-3,-6]])
S=A*GN
W=WeilRep(S)
pole=-min(e for comp in F0.values() for e in comp)
t=time.time()
B=W.nearly_holomorphic_modular_forms_basis(1, pole, prec=3)
print('basis size',len(B),'time',time.time()-t,flush=True)
# coefficient vectors: compare components g = y/A mod 1
ds=W.ds()
def vec_of_form(Fd, prec):
    out=[]
    for g in ds:
        y=tuple(QQ(A*x - A*floor(x)) for x in g)  # y = A*g mod A
        comp=Fd.get(y,{})
        for e in sorted(set(list(comp.keys()))): pass
    return out
# use weilrep's coefficient dicts
def coeffs(f):
    return f.coefficients()   # dict (g..., n) -> c
keys=set()
cs=[coeffs(b) for b in B]
for c in cs: keys|=set(c.keys())
keys=sorted(k for k in keys if k[-1]<=2)
def F0coef(k):
    g=k[:-1]; n=k[-1]
    y=tuple(QQ(A*x)-A*floor(QQ(x)) for x in g)
    return F0.get(y,{}).get(QQ(n),0)
M=matrix(QQ,[[c.get(k,0) for c in cs] for k in keys])
v=vector(QQ,[F0coef(k) for k in keys])
try:
    x=M.solve_right(v); print('F0 is in the span: yes'); print('residual zero:', (M*x-v).is_zero())
except ValueError as e:
    print('F0 NOT in span',e)
kset=set((tuple(QQ(A*x)-A*floor(QQ(x)) for x in k[:-1]),QQ(k[-1])) for k in keys)
missing=[(y,e) for y,comp in F0.items() for e in comp if e<=2 and (y,e) not in kset]
print('F0 coefficients (exp<=2) not matched to basis keys:',len(missing), missing[:5])
