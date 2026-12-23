import sys; sys.path.insert(0,'.')
from y_modp import *
from sympy import primerange
def q(l,p): return (pow(l,p-1,p*p)-1)//p % p
bad={}
for p in primerange(11,300):
    sg=sigma_dual(p); chi=1 if p%4==1 else -1
    E=chi*pow(4,-1,p)*euler_mod(p)%p
    q2=q(2,p); i4=pow(4,-1,p)
    T1,Y=YT(p,'1/64',sg)
    ok1=(Y-(q2-q2*q2*i4))%p==0 and (T1+q2*pow(2,-1,p))%p==0
    T1,Y=YT(p,'-1/128',sg)
    ok2=(Y-(4*q2-2*q2*q2+11*pow(2,-1,p)*chi*E))%p==0
    if not(ok1 and ok2): print(p,ok1,ok2)
print('done')
