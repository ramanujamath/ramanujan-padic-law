"""For any of the seven series: (1) kappa = dens_psi / (W'/log2) on the Diff-at-2 classes of odd trace;
(2) K_0(2)-covariance of the sections of L_2 and O_E; (3) unit similitudes (Phi_0(ux) = Phi_0(x), u = -1,3,5,7)."""
import numpy as np, sys, collections
import ser, lat, covtest
def kappa(D,n):
    d,od,delta,Dpar=D['d'],D['od'],D['delta'],D['Dpar']; N=2**n
    Ha=lat.hist(D['M1'],D['M2'],n).astype(float); Ha/=Ha.sum()
    A,B=ser.neighbour(D); Hb=lat.hist(A,B,n).astype(float); Hb/=Hb.sum()
    U1,U2=np.meshgrid(np.arange(N),np.arange(N),indexing='ij')
    def ordF(u1,u2):
        val=(d*u1*u1-u2*u2); o=np.full(np.shape(val),10**6,dtype=np.int64); nz=val!=0
        vv=np.abs(val[nz]); o[nz]=np.log2(vv&(-vv)).astype(np.int64); return o-2-od
    lim=2*n-2-od-1; oq=ordF(U1,U2)
    massD=Ha[(oq<lim)&((oq%2)==Dpar)].sum()
    qa=np.argwhere(Ha>0); wa=Ha[Ha>0]; qb=np.argwhere(Hb>0); wb=Hb[Hb>0]
    res=collections.Counter(); jd=lim-3
    for (i,j) in np.argwhere((oq<lim-4)&((oq%2)==Dpar)&(U1%2==1)):
        o=np.minimum(ordF((qa[:,0]-i)%N,(qa[:,1]-j)%N),lim); wp=(wa*(2.0**(o+delta+1)-1)).sum()
        ob=ordF((qb[:,0]-i)%N,(qb[:,1]-j)%N); ds=wb[ob>=jd-delta].sum()*2.0**jd
        res[(int(oq[i,j]),round(ds,6),round(wp,6))]+=1
    return massD,dict(res)
def simil(D,e=5):
    M1=[[int(x) for x in r] for r in D["M1"]]; M2=[[int(x) for x in r] for r in D["M2"]]; N=2**e; R=np.arange(N); V=[t.ravel() for t in np.meshgrid(R,R,R,R,indexing='ij')]
    qf=lambda M: sum(M[i][j]*V[i]*V[j] for i in range(4) for j in range(4) if M[i][j])//2
    Q1=qf(M1)%N; Q2=qf(M2)%N
    P=lambda i,j: np.exp(2j*np.pi*((Q1*i+Q2*j)%N)/N).mean()
    bad={u:0 for u in (-1,3,5,7)}
    for i in range(0,N):
        for j in range(0,N):
            p=P(i,j)
            for u in bad:
                if abs(P((u*i)%N,(u*j)%N)-p)>1e-9: bad[u]+=1
    return bad
if __name__=='__main__':
    for z in sys.argv[1:]:
        D=ser.data(z); A,B=ser.neighbour(D)
        print(z,'kappa classes (ordF lambda, dens_psi, Wprime/log2): ',kappa(D,6))
        print(z,'K0(2) covariance mismatches L_2, O_E:',covtest.run(D['M1'],D['M2'],D['d']),covtest.run(A,B,D['d']))
        print(z,'unit-similitude mismatches L_2:',simil(D),' O_E:',simil(dict(M1=A,M2=B)))
