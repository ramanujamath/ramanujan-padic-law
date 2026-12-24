"""Local data at 2 for rho_2 (sec/cycles.tex, prop:P3Clocal): lattice L_2, F-structure J, forms."""
from fractions import Fraction as Fr
import numpy as np, cmath
SER={'-1/12':dict(form=(2,-2,1),DF=3),'1/100':dict(form=(2,0,1),DF=6)}
def data(z):
    A,B,C=SER[z]['form']; DF=SER[z]['DF']
    S1=np.array([[B,2*C],[-2*A,-B]],dtype=object); S2=np.array([[-3,2],[-6,3]],dtype=object)
    tau=(-B+cmath.sqrt(B*B-4*A*C))/(2*A); l1=-(2*A*tau+B); l2=1j*3**0.5
    CC=int(round((l1*l2/DF**0.5).real))
    # basis of L (over Z, localized at 2 the level-6 entry 6c is 2*unit*c): e1=E11,e2=E12,e3=6E21,e4=E22
    E=[np.array(m,dtype=object) for m in ([[1,0],[0,0]],[[0,1],[0,0]],[[0,0],[6,0]],[[0,0],[0,1]])]
    def coords(M):  # M in M_2(Q) -> coords in basis E
        return [Fr(M[0][0]),Fr(M[0][1]),Fr(M[1][0])/6,Fr(M[1][1])]
    Jm=[[None]*4 for _ in range(4)]
    for j,e in enumerate(E):
        Je=S1.dot(e).dot(S2)
        c=coords([[Fr(Je[i][k])/CC for k in range(2)] for i in range(2)])
        for i in range(4): Jm[i][j]=c[i]
    return dict(S1=S1,S2=S2,CC=CC,DF=DF,J=Jm)
if __name__=='__main__':
    for z in SER:
        d=data(z); print(z,'CC',d['CC']); 
        for r in d['J']: print('  ',[str(x) for x in r])
        J=np.array(d['J'],dtype=object); print('  J^2=',[[str(x) for x in r] for r in J.dot(J)])
