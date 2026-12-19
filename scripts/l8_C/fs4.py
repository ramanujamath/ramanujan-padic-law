import sys; sys.path.insert(0,'.')
from fs3 import *
import pickle, flint
TG={'Z(x,-1)':(x,-1),'Z(x,1)':(x,1),'Z(-1,x)':(sp.Integer(-1),x),'Z(1,x)':(sp.Integer(1),x)}
def fit_const(which, primes, nmon=4):
    A,out=pickle.load(open(f'formula_{which}.pkl','rb'))
    tgt=TG[which]
    data={}
    for p in primes:
        xs,names,M=columns(p,A)
        idx={n:k for k,n in enumerate(names)}
        av=evalrat(sp.sympify(tgt[0]),xs,p); bv=evalrat(sp.sympify(tgt[1]),xs,p)
        rem=Zv(av,bv,p)
        for n,c in out.items():
            if n[1]==('B',) or c==0: continue
            cv=c.numerator*pow(c.denominator,-1,p)%p
            rem=(rem-cv*M[:,idx[n]])%p
        # fit rem = sum_j k_j x^j
        V=flint.nmod_mat([[pow(int(xs[i]),j,p) for j in range(nmon)] for i in range(nmon)],p)
        kap=V.solve(flint.nmod_mat([[int(rem[i])] for i in range(nmon)],p))
        kap=[int(kap[j,0]) for j in range(nmon)]
        chk=sum(kap[j]*np.array([pow(int(v),j,p) for v in xs],dtype=object) for j in range(nmon))
        assert all((int(a)-int(b))%p==0 for a,b in zip(chk,rem)), 'not poly'
        inv=[0]+[pow(k,-1,p) for k in range(1,p)]; Bv=0; H=0
        for k in range(1,p): Bv=(Bv+inv[k]*inv[k]*H)%p; H=(H+inv[k])%p
        q=(pow(2,p-1,p*p)-1)//p%p
        data[p]=(kap,Bv,q**3%p)
    res={}
    for j in range(nmon):
        S=2**60; ps=list(data)
        Bm=[[1,0,0]+[data[p][0][j]*S for p in ps],[0,1,0]+[data[p][1]*S for p in ps],[0,0,1]+[data[p][2]*S for p in ps]]
        for k,p in enumerate(ps): Bm.append([0,0,0]+[p*S if kk==k else 0 for kk in range(len(ps))])
        for r in flint.fmpz_mat(Bm).lll().tolist():
            r=list(map(int,r))
            if all(v==0 for v in r[3:]) and r[0]: res[j]=(Fr(-r[1],r[0]),Fr(-r[2],r[0])); break
    return res
if __name__=="__main__":
  which=sys.argv[1]
  r=fit_const(which,[1009,1013,1019,1021,1031,1033,1039,1049])
  print(which,'constant terms x^j:(B,q^3)',r)
  A,out=pickle.load(open(f'formula_{which}.pkl','rb'))
  out={k:v for k,v in out.items() if k[1]!=('B',) and v!=0}
  pickle.dump((A,out,r),open(f'formulaC_{which}.pkl','wb'))
