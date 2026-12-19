import os, random
os.environ.setdefault('ELEV','2')
from p2s import *
random.seed(1)
bad=0; tot=0
Us=[u for u in elems_mod(EL) if isunit(u)]
for (v0,ci) in random.sample(cands,30):
    for k in reps:
        base=Flhs(v0,ci,k)
        for a in random.sample(Us,3):
            tot+=1; bad+= Flhs(v0,ci,gmul((a,K(0),K(0),a.inv()),k))!=base
        for b in random.sample(elems_mod(EL),3):
            tot+=1; bad+= Flhs(v0,ci,gmul((K(1),b,K(0),K(1)),k))!=base
        # right K(4): k * (1+4X) with det 1: use lower unipotent and upper unipotent with 4*
        for b in random.sample(elems_mod(1),2):
            tot+=2
            bad+= Flhs(v0,ci,gmul(k,(K(1),4*b,K(0),K(1))))!=base
            bad+= Flhs(v0,ci,gmul(k,(K(1),K(0),4*b,K(1))))!=base
print("SER",SER,"equivariance checks",tot,"failures",bad)
