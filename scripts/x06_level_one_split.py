# Exact test (in Q(sqrt(-3))) whether D=[u-]-[u+] on X_0(6) lies in the span of
# Atkin-Lehner images of full level-one fibres. Usage: python3 x06_level_one_split.py DEPTH
# Result (depth 1,2,3): not in span.
# Exact test: is [u-]-[u+] a combination of Atkin-Lehner images of full pi_1-fibres on X_0(6)?
from fractions import Fraction as Fr
import sys
# tau = a + b*sqrt(-3), a,b in Q, b>0
def norm2(a,b): return a*a+3*b*b
def mob(M,t):
    (p,q),(r,s)=M; a,b=t
    # (p tau+q)/(r tau+s)
    na,nb=p*a+q,p*b; da,db=r*a+s,r*b
    n=norm2(da,db)
    return ((na*da+3*nb*db)/n,(nb*da-na*db)/n)
def mul(A,B): return ((A[0][0]*B[0][0]+A[0][1]*B[1][0],A[0][0]*B[0][1]+A[0][1]*B[1][1]),(A[1][0]*B[0][0]+A[1][1]*B[1][0],A[1][0]*B[0][1]+A[1][1]*B[1][1]))
I=((1,0),(0,1))
def reduce(t):
    g=I
    while True:
        a,b=t
        n=(a+Fr(1,2))//1  # shift so -1/2<=a<1/2
        if n!=0:
            t=(a-n,b); g=mul(((1,-n),(0,1)),g); continue
        if norm2(a,b)<1:
            t=mob(((0,-1),(1,0)),t); g=mul(((0,-1),(1,0)),g); continue
        break
    a,b=t
    # boundary conventions: |t|=1 and a>0 -> use S
    if norm2(a,b)==1 and a>0:
        t=mob(((0,-1),(1,0)),t); g=mul(((0,-1),(1,0)),g)
    return t,g  # t = g*t_orig
def inv(g): (p,q),(r,s)=g; return ((s,-q),(-r,p))
# P1(Z/6)
def p1norm(c,d):
    c%=6; d%=6
    best=None
    for u in (1,5):
        x=((c*u)%6,(d*u)%6)
        best=x if best is None or x<best else best
    return best
P1=sorted(set(p1norm(c,d) for c in range(6) for d in range(6) if __import__('math').gcd(__import__('math').gcd(c,d),6)==1))
assert len(P1)==12
def stab(t0):
    a,b=t0; S=[I]

    if (a,b)==(Fr(-1,2),Fr(1,2)): S+= [((0,-1),(1,1)),((1,1),(-1,0))]  # rho=-1/2+sqrt(-3)/2 stabilizers
    for M in S[1:]: assert mob(M,t0)==t0,(M,t0)
    return S
def key(t):
    t0,g=reduce(t)          # t0 = g t, so t = g^{-1} t0 ; gamma=g^{-1}, coset Gamma0(6)*gamma -> bottom row of gamma
    gam=inv(g)
    best=None
    for s in stab(t0):
        h=mul(gam,s)  # gamma*s also maps t0 to t
        x=p1norm(h[1][0],h[1][1]); best=x if best is None or x<best else best
    return (t0,best)
def point_from(t0,cd):
    # a tau in H whose key is (t0, cd): pick gamma in SL2Z with bottom row cd (mod 6)
    c,d=cd
    import math
    for C in range(c,c+60,6):
        for D in range(d,d+60,6):
            if math.gcd(C,D)==1:
                # find A,B with AD-BC=1
                for A in range(-60,60):
                    if (A*D-1)%C==0 if C else (A*D==1):
                        B=(A*D-1)//C if C else 0
                        if C==0: A,B=(1,0) if D==1 else (-1,0)
                        return mob(((A,B),(C,D)),t0)
    raise Exception
W={1:I,2:((2,1),(6,4)),3:((3,1),(6,3)),6:((0,-1),(6,0))}
rep={}
def addpt(t):
    k=key(t); rep.setdefault(k,t); return k
def fibre(a,k):
    t=rep[k]; tw=mob(W[a],t); t0,_=reduce(tw)
    out=set()
    for cd in P1:
        P=point_from(t0,cd)
        out.add(addpt(mob(W[a],P)))
    return frozenset(out)
w=(Fr(1,2),Fr(1,6))  # (3+sqrt(-3))/6
um=addpt(w); up=addpt(mob(W[2],w))
print('u-',um,'u+',up, 'W3 fixes u-:', addpt(mob(W[3],w))==um)
fibres={}; frontier=[um,up]; seen=set(frontier)
DEPTH=int(sys.argv[1])
for dep in range(DEPTH):
    new=[]
    for k in frontier:
        for a in (1,2,3,6):
            F=fibre(a,k)
            fibres[F]=1
            for q in F:
                if q not in seen: seen.add(q); new.append(q)
    frontier=new
    pts=sorted(seen,key=str); idx={k:i for i,k in enumerate(pts)}
    cols=list(fibres)
    # rank mod prime
    def rank(rows,ncol,p=1000003):
        rows=[r[:] for r in rows]; r=0
        for c in range(ncol):
            piv=next((i for i in range(r,len(rows)) if rows[i][c]%p),None)
            if piv is None: continue
            rows[r],rows[piv]=rows[piv],rows[r]; iv=pow(rows[r][c],p-2,p)
            rows[r]=[(x*iv)%p for x in rows[r]]
            for i in range(len(rows)):
                if i!=r and rows[i][c]%p:
                    f=rows[i][c]; rows[i]=[(x-f*y)%p for x,y in zip(rows[i],rows[r])]
            r+=1
        return r
    # matrix: rows = fibres (as vectors over points) -> test D in row span
    mat=[[1 if pts[j] in F else 0 for j in range(len(pts))] for F in cols]
    Dv=[0]*len(pts); Dv[idx[um]]=1; Dv[idx[up]]=-1
    r1=rank(mat,len(pts)); r2=rank(mat+[Dv],len(pts))
    print('depth',dep+1,'points',len(pts),'fibres',len(cols),'rank',r1,'with D',r2,'=> D in span' if r1==r2 else '=> not in span',flush=True)
