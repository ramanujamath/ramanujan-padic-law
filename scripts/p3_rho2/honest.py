"""rho_2 with honest neighbour sections: rho_eff = (Z'(0,phi_2)/log2) * [dens'(u*)/(W'_{u*}(phi_2)/log2)] / Z(0,psi_2)."""
import numpy as np, sys
from fractions import Fraction as Fr
import lat, neigh, hist as H0
z=sys.argv[1]; n=int(sys.argv[2])
d={'-1/12':3,'1/100':6}[z]; ustar={'-1/12':[(1,1),(1,-1)],'1/100':[(1,2),(1,-2)]}[z]
M1,M2,_=H0.forms(z); M2=[[int(x) for x in r] for r in M2]
Ha=lat.hist(M1,M2,n).astype(float); Ha/=Ha.sum()
Z1=lat.zint(Ha,d,n,lat.Lfun(d)); Z0=lat.zint(Ha,d,n)
print(f'phi_2: Z(0)={Z0:.3g} Zprime/log2={Z1:.6g}')
# Wprime/log2 at u* for phi_2 : sum_j 2^j mu(q in u + B_j)
N=2**n
def ordF(u1,u2,od):
    val=(d*u1*u1-u2*u2)
    if val==0: return 10**6
    return lat.v2(val)-2-od
od=lat.v2(d); delta=2 if d==3 else 3
def Wp(Hn,u):
    tot=0.0
    for (i,j) in np.argwhere(Hn>0):
        o=min(ordF((i-u[0])%N,(j-u[1])%N,od),2*n-2-od-1); tot+=Hn[i,j]*(2.0**(o+delta+1)-1)
    return tot
def dens(Hn,u,k=None):  # density at u: lim 2^j mu(q in u+B_j); use j = 2n-4
    j=2*n-2-od-2; tot=0.0
    for (i,jj) in np.argwhere(Hn>0):
        if ordF((i-u[0])%N,(jj-u[1])%N,od)>=j-delta: tot+=Hn[i,jj]
    return tot*2.0**j
wp=[Wp(Ha,u) for u in ustar]; print("W'/log2 at u*:",wp)
bases={'O_E':None,'2O_E+':None}
for name,cm,basis in [('O_E, c=alpha*pi',None,None),('O_E, c=alpha*pi*u5',None,'u5'),('O_F+2O_E',None,[[1,0,0,0],[0,1,0,0],[0,0,2,0],[0,0,0,2]]),
                      ('pi^-1-scaled?',None,[[1,0,0,0],[0,1,0,0],[1,0,2,0],[0,1,0,2]])]:
    if basis=='u5':
        Mb1,Mb2,_=neigh.forms(z,cmult=(Fr(5)*neigh.PI[d][0],Fr(5)*neigh.PI[d][1])); 
    else:
        Mb1,Mb2,_=neigh.forms(z,basis=basis)
    if any(Fr(x).denominator!=1 for r in Mb1+Mb2 for x in r): print(name,'non-integral'); continue
    Hb=lat.hist(Mb1,Mb2,n).astype(float); Hb/=Hb.sum()
    Zb=lat.zint(Hb,d,n)
    ds=[dens(Hb,u) for u in ustar]
    print(f'{name}: Z(0,psi)={Zb:.6g} dens at u*={ds}  rho_eff={[Z1*ds[i]/wp[i]/Zb for i in range(2)]}')
