import sys; sys.path.insert(0,'.')
from fs3 import *
import pickle
def kernel_basis(A, nmon, primes, use_products=False):
    bases={}
    for p in primes:
        xs,names,M=columns(p,A,nmon)
        keep=[k for k,n in enumerate(names) if n[1][0]=='L3' or (use_products and n[1][0]!='B')]
        mons=np.array([[pow(int(v),j,p) for j in range(nmon)] for v in xs],dtype=np.int64)
        Mk=np.column_stack([mons,M[:,keep]]); nk=[('mon',j) for j in range(nmon)]+[names[k] for k in keep]
        # kernel: rref of M^T? compute nullspace via rref of Mk (columns)
        A_=flint.nmod_mat(Mk.tolist(),p)
        R,rk=A_.rref(); n=Mk.shape[1]
        piv=[]; rows=[]
        for r in range(rk):
            row=[int(R[r,c]) for c in range(n)]
            j=next(c for c in range(n) if row[c]); piv.append(j); rows.append(row)
        free=[c for c in range(n) if c not in piv]
        vecs=[]
        for f in free:
            v={f:1}
            for j,row in zip(piv,rows):
                if row[f]: v[j]=(-row[f])%p
            vecs.append(v)
        bases[p]=(nk,free,vecs)
        print(p,'cols',n,'rank',rk,'kernel',len(free),flush=True)
    return bases
if __name__=='__main__':
    gens=[x,1-x,1+x,sp.Integer(2)]
    A=sorted([a for a in sunit_args(gens) if not a.is_number],key=str)
    primes=[1009,1013,1019,1021,1031,1033,1039,1049]
    B=kernel_basis(A,2,primes)
    nk=B[primes[0]][0]; free=B[primes[0]][1]
    assert all(B[p][1]==free for p in primes)
    rels=[]
    for i,f in enumerate(free):
        keys=set().union(*[set(B[p][2][i]) for p in primes])
        rel={nk[j]:crt_rr({p:B[p][2][i].get(j,0) for p in primes}) for j in keys}
        rels.append({k:v for k,v in rel.items() if v})
    bad=[r for r in rels if any(v is None or abs(v.denominator)>10**6 for v in r.values())]
    print('kernel relations',len(rels),'bad reconstructions',len(bad))
    pickle.dump((A,rels),open('kernel_L3.pkl','wb'))
    for r in rels[:5]: print(r)
