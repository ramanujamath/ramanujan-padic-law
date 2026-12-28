import cypari2
from fractions import Fraction as Fr
pari=cypari2.Pari(); pari.allocatemem(2*10**9)
def crt(res,mods):
    M=1
    for m in mods: M*=m
    x=0
    for r,m in zip(res,mods):
        Mi=M//m; x+=r*Mi*pow(Mi,-1,m)
    return x%M,M
def fit(data,names,W=None):
    """data: list of (p, X mod p, [basis mod p]). find integer relation c0*X = sum c_b b mod p for all p."""
    ps=[d[0] for d in data]
    cols=[]
    Xc,M=crt([d[1] for d in data],ps); cols.append(Xc)
    for j in range(len(names)):
        c,_=crt([d[2][j] for d in data],ps); cols.append(c)
    n=len(cols)
    W=W or M
    # lattice: rows e_i with last coord W*col_i ; plus row (0..0, W*M)
    rows=[]
    for i in range(n):
        r=[0]*n+[cols[i]*1]; r[i]=1; rows.append(r)
    r=[0]*n+[M]; rows.append(r)
    mat=pari.matrix(len(rows),n+1,[x for row in rows for x in row])
    # scale last column
    K=10**6
    mat2=pari.matrix(len(rows),n+1,[ (x*K if j==n else x) for row in rows for j,x in enumerate(row)])
    red=pari.qflll(mat2.mattranspose())
    B=mat2.mattranspose()*red
    best=None
    for k in range(B.ncols()):
        v=[int(B[i,k]) for i in range(n+1)]
        if v[n]==0 and v[0]!=0:
            if best is None or max(abs(x) for x in v)<max(abs(x) for x in best): best=v
    if best is None: return None
    c0=best[0]
    return {nm:Fr(-best[j+1],c0) for j,nm in enumerate(names) if best[j+1]}
