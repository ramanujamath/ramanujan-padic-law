from wzs import *
import itertools,sys
q=Fr(1,4)
T=[Fr(x,2) for x in range(-4,5)]
found=0
for s in [(0,1,1),(1,1,1),(0,0,1),(0,2,2),(0,1,2)]:
  for t in itertools.product(T,repeat=3):
    if s==(1,1,1) and t==(1,1,1): continue
    nums=[(q,s[0]),(q,s[1]),(q,s[2])]; dens=[(Fr(1),t[0]),(Fr(1,2),t[1]),(Fr(3,4),t[2])]
    for be in [Fr(x,2) for x in range(-24,25)]:
        ok=True;sols=[]
        for kk in [Fr(29,13),Fr(31,17)]:
            try: sol=solve_k(nums,dens,Fr(9),(8,be,1),kk,4)
            except ZeroDivisionError: sol=None
            if sol is None: ok=False;break
            sols.append(sol[0])
        if ok: found+=1; print('FOUND',s,t,be,sols);sys.stdout.flush()
print('done',found)
