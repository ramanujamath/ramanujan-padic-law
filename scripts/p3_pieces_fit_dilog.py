from p3_pieces_fit import *
from fit_p3dilog import sunits, li2
def run2(i, pmin=200, pmax=1000, nfit=110):
    fam,z,A,B,D=SERIES[i]; a,b,c=tri(fam)
    Sset=[2,3]
    xs=sunits(Sset)[:20]
    data=[(p,ch,S,L) for (p,ch,S,L) in load(i) if pmin<=p<=pmax and z.denominator%p and z.numerator%p]
    tg={'T1':[], 'T2':[]}; F={}
    base=['chiL','L','B','chiB','one','chi','q2','q3','chiq2','chiq3','q2q2','q2q3','q3q3','chiq2q2','chiq2q3','chiq3q3']
    for n in base: F[n]=[]
    for x in xs: F[f'Li2({x})']=[]; F[f'chiLi2({x})']=[]
    for p,ch,S,L in data:
        zp=z.numerator*pow(z.denominator,-1,p)%p; r=Fj(a,b,c,p)
        T1=T2=0; zk=1
        for k in range(p):
            wgt=(A+B*k)%p; T1=(T1+wgt*r[k][1]*zk)%p; T2=(T2+wgt*r[k][2]*zk)%p; zk=zk*zp%p
        tg['T1'].append((p,T1)); tg['T2'].append((p,T2))
        Bp=Fr(bernoulli(p-3)); Bm=Bp.numerator*pow(Bp.denominator,-1,p)%p
        q2=qlog(2,0,1,2,p)[0]%p; q3=qlog(3,0,1,2,p)[0]%p
        vals=dict(chiL=ch*L, L=L, B=Bm, chiB=ch*Bm, one=1, chi=ch, q2=q2, q3=q3, chiq2=ch*q2, chiq3=ch*q3,
                  q2q2=q2*q2, q2q3=q2*q3, q3q3=q3*q3, chiq2q2=ch*q2*q2, chiq2q3=ch*q2*q3, chiq3q3=ch*q3*q3)
        for n in base: F[n].append(vals[n]%p)
        for x in xs:
            l=li2(x,p); F[f'Li2({x})'].append(l); F[f'chiLi2({x})'].append(ch*l%p)
    names=list(F); res={}
    for nm,rows in tg.items():
        sol=lll_fit(rows[:nfit],[F[n][:nfit] for n in names])
        if not sol: res[nm]='no fit'; continue
        bvec=min(sol,key=lambda v:max(abs(x) for x in v))
        okc=sum((sum(bvec[j]*F[n][idx] for j,n in enumerate(names))-bvec[-1]*rows[idx][1])%rows[idx][0]==0 for idx in range(nfit,len(rows)))
        res[nm]=dict(height=max(map(abs,bvec)), held=f'{okc}/{len(rows)-nfit}', nfeat=len(names))
    return res
if __name__=='__main__':
    for i in map(int,sys.argv[1:]): print(i, run2(i), flush=True)
