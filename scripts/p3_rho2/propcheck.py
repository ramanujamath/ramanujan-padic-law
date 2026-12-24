"""On every class u in D (mod 2^n, ord_F reliable): ratio dens_psi(u) / (W'_u(phi_2)/log 2), psi = Char O_E."""
import numpy as np, sys, collections
import lat, neigh, hist as H0
z=sys.argv[1]; n=int(sys.argv[2]); d={'-1/12':3,'1/100':6}[z]; od=lat.v2(d); delta=2 if d==3 else 3
Dpar={'-1/12':1,'1/100':0}[z]; N=2**n
M1,M2,_=H0.forms(z); Ha=lat.hist(M1,M2,n).astype(float); Ha/=Ha.sum()
A,B,_=neigh.forms(z); Hb=lat.hist(A,B,n).astype(float); Hb/=Hb.sum()
U1,U2=np.meshgrid(np.arange(N),np.arange(N),indexing='ij')
def ordF(u1,u2):
    val=(d*u1*u1-u2*u2); o=np.full(np.shape(val),10**6,dtype=np.int64); nz=val!=0
    vv=np.abs(val[nz]); o[nz]=np.log2(vv&(-vv)).astype(np.int64); return o-2-od
lim=2*n-2-od-1; oq=ordF(U1,U2)
qa=np.argwhere(Ha>0); wa=Ha[Ha>0]; qb=np.argwhere(Hb>0); wb=Hb[Hb>0]
res=collections.Counter()
jd=lim-3
for (i,j) in np.argwhere((oq<lim-4)&((oq%2)==Dpar)):
    o=np.minimum(ordF((qa[:,0]-i)%N,(qa[:,1]-j)%N),lim); wp=(wa*(2.0**(o+delta+1)-1)).sum()
    ob=ordF((qb[:,0]-i)%N,(qb[:,1]-j)%N); ds=wb[ob>=jd-delta].sum()*2.0**jd
    key=(int(oq[i,j]), i%2, j%2, round(ds,6), round(wp,6))
    res[key]+=1
for k,v in sorted(res.items()): print('ordF,u1%2,u2%2,dens_psi,Wprime/log2:',k,'classes',v)
