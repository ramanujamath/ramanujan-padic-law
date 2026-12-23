import sys, json; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','leg_hatY'))
from yhat_modp import SER
from gpieces import pieces
from wz576modp import run as wzrun
out={}
p=13
while p<260:
    p+=1
    if any(p%d==0 for d in range(2,int(p**.5)+1)) or p in (3,): continue
    r=pieces(SER[0],p); q=wzrun(p)
    out[p]=dict(zip(['T1','Y','PA','P3','P4','Q1','Q2','Q3','PAr'],list(r)+list(q)))
json.dump(out,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data','anomalous','outside','leg_hatY_good_576_pieces.json'),'w'))
print(len(out))
