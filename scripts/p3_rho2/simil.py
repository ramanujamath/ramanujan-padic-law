"""Phi_0(u x) = Phi_0(x) for units u (similitudes of L_2 with every unit multiplier), and an explicit similitude."""
import numpy as np, sys, itertools
from fractions import Fraction as Fr
import hist as H0
from setup import data
for z in ('-1/12','1/100'):
    M1,M2,d=H0.forms(z); M2i=[[int(x) for x in r] for r in M2]; M1i=M1
    e=5; N=2**e; R=np.arange(N); V=[t.ravel() for t in np.meshgrid(R,R,R,R,indexing='ij')]
    qf=lambda M: sum(M[i][j]*V[i]*V[j] for i in range(4) for j in range(4) if M[i][j])//2
    Q1=qf(M1i)%N; Q2=qf(M2i)%N
    def P(i,j): return np.exp(2j*np.pi*((Q1*i+Q2*j)%N)/N).mean()
    # x=(i+j sqrt d)/N ; u x for u in Z: (u i + u j sqrt d)/N
    bad={u:0 for u in (-1,3,5,7)}
    for i in range(N):
        for j in range(N):
            p=P(i,j)
            for u in bad:
                if abs(P((u*i)%N,(u*j)%N)-p)>1e-9: bad[u]+=1
    print(z,'mismatches of Phi_0(ux)=Phi_0(x) on (2^-5 Z)^2:',bad)
    # explicit similitude: search integer 4x4 h (entries in -2..2) commuting with J, preserving L (det odd), with
    # q1(hv)=u q1(v), q2(hv)=u q2(v)  -> h^T M h = u M
    D=data(z); J=np.array(D['J'],dtype=object)
    M1a=np.array(M1i,dtype=object); M2a=np.array(M2i,dtype=object)
    found={}
    # h = a + b J + c K + e J K with K = right mult by S2 (sqrt -3)
    S2=D['S2']; E=[np.array(m,dtype=object) for m in ([[1,0],[0,0]],[[0,1],[0,0]],[[0,0],[6,0]],[[0,0],[0,1]])]
    def coords(M): return [Fr(M[0][0]),Fr(M[0][1]),Fr(M[1][0])/6,Fr(M[1][1])]
    K=np.array([[None]*4 for _ in range(4)],dtype=object)
    for jj,ee in enumerate(E):
        c=coords(ee.dot(S2))
        for ii in range(4): K[ii][jj]=c[ii]
    I4=np.eye(4,dtype=int).astype(object)
    def odd2(x): return Fr(x).denominator%2==1
    for a,b,c,e2 in itertools.product(range(-3,4),repeat=4):
        h=a*I4+b*J+c*K+e2*J.dot(K)
        if not all(odd2(x) for x in h.flatten()): continue
        A=h.T.dot(M1a).dot(h); B=h.T.dot(M2a).dot(h)
        nz=[(i,j) for i in range(4) for j in range(4) if M1a[i][j]!=0]
        u=Fr(A[nz[0]])/M1a[nz[0]]
        if all(Fr(A[i][j])==u*M1a[i][j] and Fr(B[i][j])==u*M2a[i][j] for i in range(4) for j in range(4)):
            if Fr(u).numerator%2 and Fr(u).denominator%2:
                cls=(Fr(u).numerator*Fr(u).denominator)%8
                found.setdefault(cls,(a,b,c,e2,str(u)))
    print(z,'similitudes h=a+bJ+cK+eJK of L_2 by unit class mod 8:',found)
