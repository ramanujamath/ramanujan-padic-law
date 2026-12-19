import sys, time
from cypari2 import Pari
pari=Pari(); pari.allocatemem(2*10**9)
N=int(sys.argv[1]); cond=int(sys.argv[2]); npr=int(sys.argv[3])
t=time.time()
mf=pari.mfinit([N,2],1); d=pari.mfdim(mf); print(N,'dim',d,time.time()-t,flush=True)
g=0; p=5; cnt=0
while cnt<npr:
    if N%p and (p-1)%cond==0:
        c=pari.charpoly(pari.mfheckemat(mf,p)); v=int(pari.subst(c,pari.variable(c),p+1)); g=pari.gcd(g,v); cnt+=1
        print(p, pari.factor(g), round(time.time()-t,1), flush=True)
    p=int(pari.nextprime(p+1))
