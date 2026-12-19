"""Outside families (Franel^4, Cooper 7, AZ): (rho) and the Kedlaya-Tuitman shape, numerically.
First row of Phi = U(x) Delta U(x^p)^{-1} for the outside families, from the deformed
recurrence (Prop. rhored(1)), and tests of (rho) and the Kedlaya-Tuitman degree shape."""
import sys
from fractions import Fraction as Fr
FAMS={'Franel4':(6,2,-64,4,Fr(1,4),3,10),'Cooper7':(13,4,-27,3,Fr(1,3),2,7),'AZ':(14,6,192,-12,Fr(1,4),3,18)}
def vmul(A,B): return [sum(A[i]*B[k-i] for i in range(k+1)) for k in range(3)]
def vinv(A):
    a0=A[0]; i0=1/a0; b1=-A[1]*i0*i0; b2=-(A[2]*i0+A[1]*b1)*i0
    return [i0,b1,b2]
def deform(a,b,c,d,N,s):  # r_n(s*v) mod v^3, n<=N
    r=[[Fr(1),Fr(0),Fr(0)]]; rm=[Fr(0)]*3
    for n in range(N):
        w=[Fr(n),Fr(s),Fr(0)]  # n + s v
        w2=vmul(w,w); 
        B=vmul([2*w[0]+1,2*w[1],0],[a*w2[0]+a*w[0]+b, a*w2[1]+a*w[1], a*w2[2]])
        C=vmul(w,[c*w2[0]+d,c*w2[1],c*w2[2]])
        w1=[w[0]+1,w[1],0]; den=vmul(vmul(w1,w1),w1)
        num=[x-y for x,y in zip(vmul(B,r[-1]),vmul(C,rm))]
        rm=r[-1]; r.append(vmul(num,vinv(den)))
    return r
def run(name,p,deg):
    a,b,c,d,al,ep,N=FAMS[name]
    rv=deform(a,b,c,d,deg,1); rp=deform(a,b,c,d,deg,p)
    Phi=[[Fr(0)]*(deg+1) for _ in range(3)]
    for n in range(deg+1):
        rhs=list(rp[n])
        i=1
        while i*p<=n:
            iv=[Fr(i),Fr(1),Fr(0)]; ivp=[[Fr(1),0,0],iv,vmul(iv,iv)]
            s=[Fr(0)]*3
            for j in range(3):
                s=[x+Phi[j][n-i*p]*y for x,y in zip(s,ivp[j])]
            s=vmul(s,rv[i]); rhs=[x-y for x,y in zip(rhs,s)]
            i+=1
        for j in range(3): Phi[j][n]=rhs[j]
    G=[[ (p**j)*rv[k][j] if k<p else Fr(0) for k in range(deg+1)] for j in range(3)]
    P3=p**3
    integral=all(x.denominator%p for j in range(3) for x in Phi[j])
    def m(x,M): return x.numerator*pow(x.denominator,-1,M)%M
    hi=all(m(Phi[j][n]-G[j][n],P3)==0 for j in range(3) for n in range(2*p,deg+1))
    # degrees p..2p-1: Phi_0j - G_j == p^2 * c_j * R, c=(1,3,2)
    R=[m((Phi[0][n]-G[0][n])/p**2,p) if m(Phi[0][n]-G[0][n],p**2)==0 else None for n in range(p,2*p)]
    mid=all(R[k] is not None for k in range(p)) and all(m(Phi[j][n]-G[j][n]-[1,3,2][j]*p**2*R[n-p],P3)==0 for j in range(3) for n in range(p,2*p))
    low=all(m(Phi[j][n]-G[j][n],P3)==0 for j in range(3) for n in range(p))
    return integral,low,mid,hi
for name in FAMS:
    a,b,c,d,al,ep,N=FAMS[name]
    for p in (7,11,13,17):
        if (N*b*c*(c+d))%p==0: continue
        print(name,p,'p-integral, deg<p, deg p..2p (shape p^2 R (1,3,2)), deg 2p..11p:',run(name,p,11*p),flush=True)

def mid_shape(name,p):
    a,b,c,d,al,ep,N=FAMS[name]
    deg=2*p
    rv=deform(a,b,c,d,deg,1); rp=deform(a,b,c,d,deg,p)
    Phi=[[Fr(0)]*(deg+1) for _ in range(3)]
    for n in range(deg+1):
        rhs=list(rp[n]); i=1
        while i*p<=n:
            iv=[Fr(i),Fr(1),Fr(0)]; ivp=[[Fr(1),0,0],iv,vmul(iv,iv)]
            s=[Fr(0)]*3
            for j in range(3): s=[x+Phi[j][n-i*p]*y for x,y in zip(s,ivp[j])]
            s=vmul(s,rv[i]); rhs=[x-y for x,y in zip(rhs,s)]; i+=1
        for j in range(3): Phi[j][n]=rhs[j]
    def m(x,M): return x.numerator*pow(x.denominator,-1,M)%M
    G=[[ (p**j)*rv[k][j] for k in range(p)] for j in range(3)]
    D=[[m((Phi[j][p+k])/p**2,p) for k in range(p)] for j in range(3)]  # G_j has degree <p
    # v_k, s_k mod p
    v=[1,b]; s=[0,1]
    for n in range(1,p-1):
        for seq in (v,s):
            seq.append(((2*n+1)*(a*n*n+a*n+b)*seq[n]-n*(c*n*n+d)*seq[n-1])*pow((n+1)**3,-1,p)%p)
    # epsilon_p
    eps = 1 if name!='AZ' else (1 if p%3==1 else -1)
    out=[]
    for j in range(3):
        # fit D_j[k] = A v_k + B s_k
        A=D[j][0]*pow(v[0],-1,p)%p; B=(D[j][1]-A*v[1])%p
        ok=all((D[j][k]-A*v[k]-B*s[k])%p==0 for k in range(p))
        out.append((j,ok,A,B, (B*pow(ep*d*eps,-1,p))%p if (ep*d*eps)%p else None))
    return out
for name in FAMS:
    a,b,c,d,al,ep,N=FAMS[name]
    for p in (7,11,13,17,19,23):
        if (N*b*c*(c+d))%p==0: continue
        print(name,p,[(j,ok,'B/(e*d*eps)=%s'%r) for (j,ok,A,B,r) in mid_shape(name,p)],flush=True)

# ---- Kedlaya-Tuitman shape: top degree of P(x)^{2p+1} Phi_0j mod p^3 ----
def frow(name,p,deg):
    a,b,c,d,al,ep,N=FAMS[name]
    rv=deform(a,b,c,d,deg,1); rp=deform(a,b,c,d,deg,p)
    Phi=[[Fr(0)]*(deg+1) for _ in range(3)]
    for n in range(deg+1):
        rhs=list(rp[n]); i=1
        while i*p<=n:
            iv=[Fr(i),Fr(1),Fr(0)]; ivp=[[Fr(1),0,0],iv,vmul(iv,iv)]
            s=[Fr(0)]*3
            for j in range(3): s=[x+Phi[j][n-i*p]*y for x,y in zip(s,ivp[j])]
            s=vmul(s,rv[i]); rhs=[x-y for x,y in zip(rhs,s)]; i+=1
        for j in range(3): Phi[j][n]=rhs[j]
    return Phi
def md(x,M): return x.numerator*pow(x.denominator,-1,M)%M
def pm(A,B,M,P):
    R=[0]*M
    for i,x in enumerate(A[:M]):
        if x:
            for j,y in enumerate(B[:M-i]): R[i+j]=(R[i+j]+x*y)%P
    return R
for name in FAMS:
    a,b,c,d,al,ep,N=FAMS[name]
    for p in (7,11,13):
        if (N*b*c*(c+d))%p==0: continue
        M=11*p; Phi=frow(name,p,M-1)
        # column divisibility: Phi_0j divisible by p^j?
        div=[all(md(x,p**j)==0 for x in Phi[j]) for j in range(3)]
        out=[]
        for m in (3,):
            P=p**m; K=(m-1)*p+1
            La=[1]
            for _ in range(K): La=pm(La,[1,-2*a,c],M,P)
            tops=[]
            for j in range(3):
                q=pm([md(x,P) for x in Phi[j]],La,M,P)
                tops.append(max([n for n in range(M) if q[n]] or [-1]))
            out.append((m,2*K,tops,[t-2*K for t in tops]))
        print(name,p,'col div',div,'(m, 2K, top degrees, excess over 2K):',out,'  (1+alpha)p=',float((1+al)*p),flush=True)
