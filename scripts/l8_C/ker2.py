import sys; sys.path.insert(0,'.')
from ker import *
def fitBq(vals,primes):
    data={}
    for p in primes:
        inv=[0]+[pow(k,-1,p) for k in range(1,p)]; Bv=0; H=0
        for k in range(1,p): Bv=(Bv+inv[k]*inv[k]*H)%p; H=(H+inv[k])%p
        q=(pow(2,p-1,p*p)-1)//p%p; data[p]=(vals[p],Bv,q**3%p)
    S=2**60; ps=list(primes)
    Bm=[[1,0,0]+[data[p][0]*S for p in ps],[0,1,0]+[data[p][1]*S for p in ps],[0,0,1]+[data[p][2]*S for p in ps]]
    for k,p in enumerate(ps): Bm.append([0,0,0]+[p*S if kk==k else 0 for kk in range(len(ps))])
    for r in flint.fmpz_mat(Bm).lll().tolist():
        r=list(map(int,r))
        if all(v==0 for v in r[3:]) and r[0]: return (Fr(-r[1],r[0]),Fr(-r[2],r[0]))
    return None
if __name__=='__main__':
    gens=[x,1-x,1+x,sp.Integer(2)]
    A=sorted([a for a in sunit_args(gens) if not a.is_number],key=str)
    primes=[1009,1013,1019,1021,1031,1033,1039,1049,1051,1061]
    NM=int(sys.argv[1]) if len(sys.argv)>1 else 2
    B=kernel_basis(A,NM,primes,use_products=True)
    nk=B[primes[0]][0]; free=B[primes[0]][1]
    assert all(B[p][1]==free for p in primes)
    rels=[]; nbad=0
    for i,f in enumerate(free):
        keys=set().union(*[set(B[p][2][i]) for p in primes])
        rel={}
        for j in keys:
            if nk[j][0]=='mon':
                fb=fitBq({p:B[p][2][i].get(j,0) for p in primes},primes)
                if fb is None: nbad+=1
                rel[('const',nk[j][1])]=fb
            else:
                v=crt_rr({p:B[p][2][i].get(j,0) for p in primes})
                if v is None or v.denominator>10**5: nbad+=1
                if v: rel[nk[j]]=v
        rels.append(rel)
    print('kernel relations',len(rels),'bad',nbad)
    pickle.dump((A,rels),open(f'kernel_full_{NM}.pkl','wb'))
