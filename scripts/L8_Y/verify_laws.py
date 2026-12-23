"""Verify for the five rational-W L8 series, at all admissible primes in [lo,hi):
  (Y)   Y == D_p(Y_inf) + ((c_z+B)/8) chi E_{p-3}  (mod p), D_p the dictionary of dict_check.py
  (R')  R'(0) == chi_{-4}(p) B (mod p)
Writes data/anomalous/outside/L8_Y_laws.txt"""
import sys, os; sys.path.insert(0,'.')
from dict_check import *
KAP={'1/64':F(-1,4),'1/1600':F(19,4),'-1/128':F(7,4),'-1/768':F(25,12),'-1/156800':F(1057,4)}
lo,hi=int(sys.argv[1]),int(sys.argv[2])
lines=[]
for name in ARCH:
    A,B,z=SERIES[name]; cz=16*KAP[name]-2*A; YE=(cz+B)/8
    n=bad=badR=0
    for p in primerange(lo,hi):
        if any(Fr(x).numerator%p==0 or Fr(x).denominator%p==0 for x in [A,B,z,3,5,7]): continue
        sg=sigma_dual(p); chi=1 if p%4==1 else -1
        E=chi*pow(4,-1,p)*euler_mod(p)%p
        T1,Y=YT(p,name,sg)
        n+=1; bad+=(Y-image(name,p)-md(YE,p)*chi*E)%p!=0
        R0,R1=rdual(p,name); badR+=(R1-chi*B)%p!=0
    s=f"({A}+{B}n, {z}): c_z={cz}, (c_z+B)/8={YE}; primes {lo}<=p<{hi}: {n}; Y-law failures {bad}; R'(0)==chi*B failures {badR}"
    print(s); lines.append(s)
os.makedirs('../../data/anomalous/outside',exist_ok=True)
with open('../../data/anomalous/outside/L8_Y_laws.txt','a') as fh: fh.write('\n'.join(lines)+'\n')
