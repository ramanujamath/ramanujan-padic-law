import numpy as np, itertools, sys
from fractions import Fraction as Fr
from setup import data
z=sys.argv[1]; D=data(z); J=np.array(D['J'],dtype=object); d=D['DF']
G6=np.array([[0,0,0,1],[0,0,-6,0],[0,-6,0,0],[1,0,0,0]],dtype=object) # B(x,y) for det on basis E (B(x,x)=2det)
# check: det(a,b,6c,d)=ad-6bc ; B = 2*... Gram of B: B(e1,e4)=1, B(e2,e3)=-6
def B(v,w): return v.dot(G6).dot(w)
def Qa(v): # (rational part, sqrt d part)
    return (Fr(B(v,v),4), Fr(B(J.dot(v),v),4*d))
def Ba(v,w): r1=Qa(v+w); r2=Qa(v); r3=Qa(w); return (r1[0]-r2[0]-r3[0], r1[1]-r2[1]-r3[1])
e=[np.array(r,dtype=object) for r in np.eye(4,dtype=int).tolist()]
print('J selfadjoint:', all(B(J.dot(x),y)==B(x,J.dot(y)) for x in e for y in e))
for x in e: print([ (str(Ba(x,y)[0]),str(Ba(x,y)[1])) for y in e])
# trace dual of Q(L): q1=det=2*Qa0 ; q2 = tr(sqrt d Qa) = 2 d Qa1
print('q1 vals',[2*Qa(x)[0] for x in e],'q2 on basis', [2*d*Qa(x)[1] for x in e])
print('q2 B', [[str(2*d*Ba(x,y)[1]) for y in e] for x in e])
