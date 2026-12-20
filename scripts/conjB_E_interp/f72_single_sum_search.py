from math import comb
from itertools import product
def u(n): return sum((-1)**k*8**(n-k)*comb(n,k)*sum(comb(k,j)**3 for j in range(k+1)) for k in range(n+1))
U=[u(n) for n in range(9)]
xs=[1,-1,2,-2,3,-3,4,-4,6,-6,8,-8,9,-9,12,-12,16,-16,27,-27,32,-32,64,-64]
base=[lambda n,k:comb(n,k),lambda n,k:comb(n+k,k),lambda n,k:comb(2*k,k),lambda n,k:comb(2*n-2*k,n-k),lambda n,k:comb(n,2*k),lambda n,k:comb(3*k,k)]
nm=['C(n,k)','C(n+k,k)','C(2k,k)','C(2n-2k,n-k)','C(n,2k)','C(3k,k)']
tab={}
for n in range(9):
    for k in range(n+1):
        tab[(n,k)]=[f(n,k) for f in base]
hits=0
for exps in product(range(4),repeat=6):
    if sum(exps)>6: continue
    vals=[[1]*(n+1) for n in range(9)]
    pre=[[ __import__('math').prod(tab[(n,k)][i]**exps[i] for i in range(6)) for k in range(n+1)] for n in range(9)]
    for x in xs:
        for y in xs:
            ok=True
            for n in range(1,7):
                if sum(pre[n][k]*x**k*y**(n-k) for k in range(n+1))!=U[n]: ok=False;break
            if ok:
                print(exps,x,y,[ (nm[i],exps[i]) for i in range(6) if exps[i]]); hits+=1
print('hits',hits)
