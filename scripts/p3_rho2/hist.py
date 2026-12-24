"""Histogram of (q1,q2)(v) mod 2^n for v in L_2 mod 2^n; q1 = det = tr Q_alpha, q2 = tr(sqrt(d) Q_alpha)."""
import numpy as np, sys
from setup import data
from fractions import Fraction as Fr
def forms(z):
    D=data(z); J=np.array(D['J'],dtype=object); d=D['DF']
    G6=np.array([[0,0,0,1],[0,0,-6,0],[0,-6,0,0],[1,0,0,0]],dtype=object)
    G2=(J.T.dot(G6)+G6.dot(J))  # B(Jv,w)+B(v,Jw) ; q2(v)=B(Jv,v)/2 = v^T (G2/4) v
    # q1(v)=det=v^T G6 v /2 ; q2 = v^T (G6 J) v / 2
    M1=G6; M2=G6.dot(J)
    return [[int(M1[i][j]) for j in range(4)] for i in range(4)],[[Fr(M2[i][j]) for j in range(4)] for i in range(4)],d
def hist(z,n):
    M1,M2,d=forms(z)
    assert all(x.denominator==1 for r in M2 for x in r)
    M2=[[int(x) for x in r] for r in M2]
    N=2**n; R=np.arange(N,dtype=np.int64)
    x3,x4=[t.ravel() for t in np.meshgrid(R,R,indexing='ij')]
    H=np.zeros((N,N),dtype=np.int64)
    def qf(M,v):
        s=0
        for i in range(4):
            for j in range(4):
                if M[i][j]: s=s+M[i][j]*v[i]*v[j]
        return s
    for x1 in range(N):
        for x2 in range(N):
            v=[x1,x2,x3,x4]
            q1=(qf(M1,v)//2)%N; q2=(qf(M2,v)//2)%N
            np.add.at(H,(q1,q2),1)
    return H
if __name__=='__main__':
    z=sys.argv[1]; n=int(sys.argv[2])
    H=hist(z,n); np.save(f'/tmp/H_{z.replace("/","_")}_{n}.npy',H); print(H.sum(), (H>0).sum())
