"""Vector-valued lift of f = A/h (prop:Gepsinput) for the lattice L of X_0(6)^2, dual Weil representation
(coefficient of q^{-m} e_mu pairs with vectors of norm m in mu+L). Prints the principal part and checks
that the computed Fourier coefficients are integers. numpy only."""
import numpy as np, itertools, math
N=6
mus=[(b,g) for b in range(N) for g in range(N)]
idx={m:i for i,m in enumerate(mus)}
def Qf(m): b,g=m; return (b*g/ N)%1
def bil(m,n): return ((m[0]*n[1]+n[0]*m[1])/N)%1
e=lambda x: np.exp(2j*np.pi*x)
T=np.diag([e(Qf(m)) for m in mus])
S=np.array([[e(-bil(m,n)) for m in mus] for n in mus])/N   # S[n,m]: coefficient of e_n in rho(S)e_m
I=np.eye(36)
Z=S@S
print('S^2 = e_{-mu}?', np.allclose(Z, np.array([[1.0 if n==((-m[0])%N,(-m[1])%N) else 0 for m in mus] for n in mus])))
print('(ST)^3=S^2', np.allclose(np.linalg.matrix_power(S@T,3),Z))
def rho(M):
    a,b,c,d=M
    # decompose via Euclid: M = T^k ... using standard algorithm
    R=I.astype(complex)
    # reduce: find word with M = product; use loop on (a,b,c,d)
    word=[]
    A=np.array([[a,b],[c,d]])
    while A[1,0]!=0:
        k=A[0,0]//A[1,0]
        # A = T^k * A'  where A' = T^-k A
        word.append(('T',k)); A=np.array([[1,-k],[0,1]])@A
        # A = S * A'' where A''= S^-1 A ; S=[[0,-1],[1,0]], S^-1=[[0,1],[-1,0]]
        word.append(('S',1)); A=np.array([[0,1],[-1,0]])@A
    # now A upper triangular with A[1,0]=0: A = ±T^m
    sgn=A[0,0]; m=A[0,1]*sgn
    for w,k in word:
        R=R@(np.linalg.matrix_power(T,k) if k>=0 else np.linalg.matrix_power(np.linalg.inv(T),-k)) if w=='T' else R@S
    R=R@(np.linalg.matrix_power(T,m) if m>=0 else np.linalg.matrix_power(np.linalg.inv(T),-m))
    if sgn<0: R=R@Z
    return R
e0=np.zeros(36); e0[idx[(0,0)]]=1
for M in [(1,1,6,7),(5,2,6,3),(7,1,6,1),(1,0,6,1)]:
    print('Gamma0(6) fixes e0:',M, np.allclose(rho(M)@e0,e0))
# coset reps and principal parts
eps={1:1,2:-1,3:1,6:-1}
W={2:(2,-1,6,-2),3:(3,1,6,3),6:(0,-1,6,0)}
reps=[((1,0,0,1),1)]+[((0,-1,1,j),6) for j in range(6)]+[((1,j,2,2*j+1),3) for j in range(3)]+[((1,j,3,3*j+1),2) for j in range(2)]
pp={}  # (exponent, mu) -> coeff
for g,Q in reps:
    a,b,c,d=g
    if Q==1: Mm=np.array([[1,0],[0,1]],float)
    else:
        w=np.array(W[Q],float).reshape(2,2)/math.sqrt(Q)
        Mm=np.linalg.inv(w)@np.array([[a,b],[c,d]],float)
    assert abs(Mm[1,0])<1e-12
    A_,B_,D_=Mm[0,0],Mm[0,1],Mm[1,1]
    coef=eps[Q]*D_**2*e(-B_/D_); expo=A_/D_   # principal term coef*q^{-expo}
    v=np.linalg.inv(rho(g))@e0*coef
    for i,x in enumerate(v):
        if abs(x)>1e-9:
            key=(round(expo,6),mus[i]); pp[key]=pp.get(key,0)+x
for k,v in sorted(pp.items()):
    if abs(v)>1e-9: print('q^-%s e_%s : %s'%(k[0],k[1],np.round(v,8)))
# full Fourier coefficients of F from f's expansion
fc=[1, 8, 25, 112, 267, 752, 1717, 3984, 8298, 17648, 34503, 68000]  # q^{-1+k}
coef={}
for g,Q in reps:
    a,b,c,d=g
    if Q==1: Mm=np.eye(2)
    else:
        w=np.array(W[Q],float).reshape(2,2)/math.sqrt(Q); Mm=np.linalg.inv(w)@np.array([[a,b],[c,d]],float)
    A_,B_,D_=Mm[0,0],Mm[0,1],Mm[1,1]
    v=np.linalg.inv(rho(g))@e0
    for k,cn in enumerate(fc):
        n=k-1; ex=n*A_/D_; amp=eps[Q]*D_**2*e(n*B_/D_)*cn
        for i,x in enumerate(v):
            if abs(x)>1e-12:
                key=(mus[i],round(ex,6)); coef[key]=coef.get(key,0)+amp*x
bad=0
for (m,ex),val in sorted(coef.items()):
    if ex<=1.0 and abs(val)>1e-8:
        print(m,ex,np.round(val,6))
    if abs(val.imag)>1e-8 or abs(val.real-round(val.real))>1e-6: bad+=1
print('non-integral coefficients:',bad,'of',len(coef))
