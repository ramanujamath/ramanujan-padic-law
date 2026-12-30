"""Half-split test for R_p of cor:eR (task 3, 2026-12-30). R_p = sum_{k<=p-2} t_k with
 t_k = (-1)^k H_{k+1}(y'_k/(k+1) - f_k/(k+1)^2) mod p. Pieces: k<(p-1)/2, k>=(p-1)/2, k<=p/3, p/3<k<=2p/3, k>2p/3.
 Each is fitted by CRT + LLL (python-flint) against 25 weight-three quantities: B_{p-3}, the cubic monomials in q_p(2), q_p(3),
 q_p(2)H2_[p/3], q_p(3)H2_[p/3], q_p(2)H2_[p/4], q_p(3)H2_[p/4], H3_[p/4], and Li3(x)=sum_{0<j<p} x^j/j^3 for 15 rational x.
 Positive control: the whole sum R_p is recovered (a combination equal to (13/8)B - 9q_p(2)^3 modulo the relations among the basis).
 Usage: python3 -I r_halves.py lo hi
"""
import sys, math, flint
def primes(a,b):
    s=bytearray([1])*b; s[0]=s[1]=0
    for i in range(2,int(b**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [p for p in range(a,b) if s[p]]
def data(p):
    I=[0,1]
    for i in range(2,p): I.append((p-(p//i)*I[p%i])%p)
    f=[1]; y=[0]
    for k in range(1,p-1):
        a=7*k*(k-1)+2; ad=7*(2*k-1); b=8*(k-1)**2; bd=16*(k-1)
        F1=f[k-1]; F2=f[k-2] if k>=2 else 0; Y1=y[k-1]; Y2=y[k-2] if k>=2 else 0
        fk=(a*F1+b*F2)*I[k]*I[k]%p
        yk=(a*Y1+ad*F1+b*Y2+bd*F2-2*k*fk)*I[k]*I[k]%p
        f.append(fk); y.append(yk)
    H=0; terms=[]
    for k in range(p-1):
        H=(H+I[k+1])%p
        terms.append((-1)**k*H*(y[k]*I[k+1]-f[k]*I[k+1]*I[k+1])%p)
    return I,f,y,terms
def Hs(I,n,s,p): return sum(pow(I[j],s,p) for j in range(1,n+1))%p
def li3(x,p,I):
    t=0; xp=1
    for j in range(1,p):
        xp=xp*x%p; t+=xp*I[j]**3
    return t%p
def basis(p,I):
    q2=(pow(2,p-1,p*p)-1)//p%p; q3=(pow(3,p-1,p*p)-1)//p%p
    B=(-Hs(I,(p-1)//2,3,p)*I[2])%p
    h23=Hs(I,p//3,2,p); h24=Hs(I,p//4,2,p); h34=Hs(I,p//4,3,p)
    b={'B':B,'q2^3':q2**3,'q2^2q3':q2*q2*q3,'q2q3^2':q2*q3*q3,'q3^3':q3**3,
       'q2H2_3':q2*h23,'q3H2_3':q3*h23,'q2H2_4':q2*h24,'H3_4':h34,'q3H2_4':q3*h24}
    for x in [(-1,8),(-8,1),(9,8),(8,9),(2,1),(-2,1),(1,2),(-1,2),(1,9),(9,1),(-1,3),(3,1),(1,4),(-3,1),(3,2)]:
        v=x[0]*pow(x[1],-1,p)%p; b['Li3(%d/%d)'%x]=li3(v,p,I)
    return {k:v%p for k,v in b.items()}
def crt(rs,ms):
    M=math.prod(ms); x=0
    for r,m in zip(rs,ms):
        Mi=M//m; x+=r*Mi*pow(Mi,-1,m)
    return x%M, M
def fit(rows, names):
    ps=[p for p,_,_ in rows]
    cols=[crt([b[n] for _,b,_ in rows],ps)[0] for n in names]
    Y,M=crt([y for _,_,y in rows],ps)
    w=cols+[(-Y)%M]; n=len(w); K=M
    L=[[1 if i==j else 0 for j in range(n)]+[K*w[i]] for i in range(n)]; L.append([0]*n+[K*M])
    R=flint.fmpz_mat(L).lll(); out=[]
    for i in range(R.nrows()):
        row=[int(R[i,j]) for j in range(n+1)]
        if row[-1]==0 and row[n-1]!=0 and max(abs(c) for c in row[:n])<10**6: out.append(row[:n])
    return out
if __name__=='__main__':
    lo,hi=int(sys.argv[1]),int(sys.argv[2])
    rows={}
    names=None
    for p in primes(lo,hi):
        I,f,y,T=data(p); b=basis(p,I); names=list(b)
        h=(p-1)//2; t3=p//3; t23=(2*p)//3
        pieces={'total':sum(T),'k<h':sum(T[:h]),'k>=h':sum(T[h:]),'k<=p/3':sum(T[:t3+1]),'k>2p/3':sum(T[t23+1:]),
                'p/3<k<=2p/3':sum(T[t3+1:t23+1])}
        for nm,v in pieces.items(): rows.setdefault(nm,[]).append((p,b,v%p))
    for nm,rw in rows.items():
        res=fit(rw,names)
        print(nm, len(rw), 'primes:', 'NO LAW' if not res else [ {names[i]:'%d/%d'%(c, r[-1]) for i,c in enumerate(r[:-1]) if c} for r in res[:2]])
