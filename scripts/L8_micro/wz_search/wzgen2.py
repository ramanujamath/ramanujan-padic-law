from wzgen import *
for a in [Fr(1,4),Fr(3,8),Fr(1,3),Fr(1,5),Fr(1,8),Fr(2,7)]:
  for bn in range(-12,37):
    b=Fr(bn,24)
    if b<=0: continue
    for c in [Fr(1,2),Fr(3,2),Fr(1)]:
      r=test([(b,0),(a,1),(a,1)],[(Fr(1),Fr(3,2)),(c,Fr(3,2)),(b+Fr(1,2),0)])
      if r: print('a',a,'b',b,'c',c,r[0][1],r[0][2],flush=True)
