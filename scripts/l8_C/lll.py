from fractions import Fraction as Fr
def lll(B, delta=Fr(3,4)):
    B=[list(map(int,r)) for r in B]; n=len(B)
    def dot(u,v): return sum(a*b for a,b in zip(u,v))
    def gso(B):
        Bs=[]; mu=[[Fr(0)]*n for _ in range(n)]
        for i in range(n):
            v=[Fr(x) for x in B[i]]
            for j in range(i):
                mu[i][j]=dot(B[i],Bs[j])/dot(Bs[j],Bs[j]) if dot(Bs[j],Bs[j]) else Fr(0)
                v=[a-mu[i][j]*b for a,b in zip(v,Bs[j])]
            Bs.append(v)
        return Bs,mu
    Bs,mu=gso(B); k=1
    while k<n:
        for j in range(k-1,-1,-1):
            q=round(mu[k][j])
            if q:
                B[k]=[a-q*b for a,b in zip(B[k],B[j])]
                Bs,mu=gso(B)
        if dot(Bs[k],Bs[k])>=(delta-mu[k][k-1]**2)*dot(Bs[k-1],Bs[k-1]): k+=1
        else:
            B[k],B[k-1]=B[k-1],B[k]; Bs,mu=gso(B); k=max(k-1,1)
    return B
