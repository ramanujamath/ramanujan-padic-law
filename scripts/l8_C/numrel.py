import sys; sys.path.insert(0,'.')
from fcmzv import *
from lll import lll
import sympy as sp
def qrel(words, primes, scale=2**30):
    """find small Gaussian-integer relations sum (a_j+b_j i) zeta(w_j) = 0 mod p for all p in primes"""
    n=len(words); M=1
    for p in primes: M*=p
    colR=[];colJ=[]
    for j in range(n):
        for part in (0,1):  # unknown a_j (part0) or b_j (part1)
            rr=[];jj=[]
            for p in primes:
                x,y=zval(words[j],p) if not callable(words[j]) else words[j](p)
                if part==0: rr.append(x%p); jj.append(y%p)
                else: rr.append((-y)%p); jj.append(x%p)
            colR.append(int(sp.ntheory.modular.crt(primes,rr)[0])); colJ.append(int(sp.ntheory.modular.crt(primes,jj)[0]))
    m=2*n; rows=[]
    for k in range(m):
        r=[0]*m+[colR[k]*scale,colJ[k]*scale]; r[k]=1; rows.append(r)
    rows.append([0]*m+[M*scale,0]); rows.append([0]*m+[0,M*scale])
    red=lll(rows)
    return [r[:m] for r in red if r[m]==0 and r[m+1]==0 and any(r[:m])]
if __name__=='__main__':
    for pm in (1,3):
        primes=[p for p in sp.primerange(11,200) if p%4==pm][:10]
        ws=[((1,0),(1,1)),((1,0),(1,2)),((1,1),(1,2))]
        print(pm, qrel(ws,primes)[:3])
