"""prop:xiint (2026-12-20): integrality of the Eisenstein solution xi.
Exact check, in degrees < L, of  p^3 xi0^{(0)} = p^3 Xi - sum_j Phi_0j tau'_j,  where
  xi^{(0)} = y_3(x) - p^-3 Phi(x) y_3(x^p)   (Dwork solution for the lift x -> x^p, constant term 0),
  Xi = F * sum_{n>=1} (h_n - h_{n/p})/n^3 q^n = F * sum_n h_{n'}/n'^3 q^n  (lift q -> q^p; n' = prime-to-p part of n),
  tau' = last column of the transport Yhat(x^p) Yhat(sigma_c(x))^{-1}, sigma_c(x) = x(q(x)^p),
and of the p-integrality of xi0^{(0)}, Xi and p^{j-3} tau'_j.
Usage: python3 xi_integrality_check.py a b c p [L]"""
import sys, os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import cm_line_cfamily as C
from fractions import Fraction as Fr
from math import comb
a,b,c,p=map(int,sys.argv[1:5]); L=int(sys.argv[5]) if len(sys.argv)>5 else 3*p
C.P=p
def mul(A,B):
    R=[Fr(0)]*L
    for i,x in enumerate(A):
        if x:
            for j in range(L-i):
                if B[j]: R[i+j]+=x*B[j]
    return R
def inv(A):
    Y=[Fr(0)]*L; Y[0]=1/A[0]
    for n in range(1,L): Y[n]=-sum(A[k]*Y[n-k] for k in range(1,n+1) if A[k])*Y[0]
    return Y
def exp_(A):  # A[0]=0
    R=[Fr(0)]*L; R[0]=Fr(1); T=R[:]
    for k in range(1,L):
        T=[x/k for x in mul(T,A)]; R=[r+t for r,t in zip(R,T)]
        if not any(T): break
    return R
def log1p_(A): # log(1+A), A[0]=0
    R=[Fr(0)]*L; T=[Fr(int(n==0)) for n in range(L)]
    for k in range(1,L):
        T=mul(T,A); R=[r+(-1)**(k+1)*t/k for r,t in zip(R,T)]
        if not any(T): break
    return R
def comp(A,B): # A(B(x)), B[0]=0
    R=[Fr(0)]*L; T=[Fr(int(n==0)) for n in range(L)]
    for k in range(L):
        if A[k]: R=[r+A[k]*t for r,t in zip(R,T)]
        T=mul(T,B)
        if not any(T): break
    return R
th=lambda S:[n*S[n] for n in range(L)]
u=[Fr(1),Fr(b)]
for n in range(1,L): u.append(((a*n*n+a*n+b)*u[n]-c*n*n*u[n-1])/((n+1)**2))
F=[comb(2*n,n)*u[n] for n in range(L)]
Pp=[Fr(1),Fr(-4*a),Fr(16*c)]+[Fr(0)]*(L-3)
sP=exp_([x/2 for x in log1p_([Fr(0)]+Pp[1:])])
w=inv(mul(F,sP))
lq=[Fr(0)]+[w[n]/n for n in range(1,L)]
q=[Fr(0)]+exp_(lq)[:L-1]          # q(x)=x*exp(...)
# inverse series x(q)
xq=[Fr(0),Fr(1)]+[Fr(0)]*(L-2)
for it in range(L):
    e=comp(q,xq); e[1]-=1
    if not any(e): break
    # Newton-free fixed point: x <- x - (q(x)-y)
    xq=[xi-ei for xi,ei in zip(xq,e)]
hx=mul(mul(F,F),sP); hq=comp(hx,xq)
def cn(n):
    m=n
    while m%p==0: m//=p
    return hq[m]/Fr(m**3)
Sq=[Fr(0)]+[cn(n) for n in range(1,L)]
Xi=mul(F,comp(Sq,q))
# sigma(x)=x(q(x)^p)
qp=[Fr(1) if n==0 else Fr(0) for n in range(L)]
for _ in range(p): qp=mul(qp,q)
sig=comp(xq,qp)
ratio=[sig[n+p] if n+p<L else Fr(0) for n in range(L)]  # sigma/x^p
assert ratio[0]==1
Dp=[-x for x in log1p_([Fr(0)]+ratio[1:])]               # Delta' = log(x^p/sigma)
ia=inv(Pp)
am=[[0,2*b,-12*c],[0,2*(a+2*b),-44*c],[0,6*a,-48*c]]
m=[mul([Fr(x) for x in am[j]]+[Fr(0)]*(L-3),ia) for j in range(3)]
Z=[Fr(0)]*L; I1=[Fr(int(n==0)) for n in range(L)]
Mh=[[Z,I1,Z,Z],[Z,Z,I1,Z],[m[0],m[1],m[2],ia],[Z,Z,Z,Z]]
D=[[I1 if i==j else Z for j in range(4)] for i in range(4)]
tau=[Z[:] for _ in range(3)]
Dpn=I1[:]; fact=1
for n in range(L):
    for j in range(3):
        tau[j]=[t+y/fact for t,y in zip(tau[j],mul(Dpn,comp(D[j][3],sig)))]
    Dpn=mul(Dpn,Dp); fact*=(n+1)
    if not any(Dpn): break
    D=[[ [x+y for x,y in zip(th(D[i][j]), [sum(v) for v in zip(*[mul(D[i][k],Mh[k][j]) for k in range(4)])])] for j in range(4)] for i in range(4)]
Phi=C.frob_rows(a,b,c,p,L)
# X = xi0^{(0)} for x^p lift (same recurrence as conjB_anomaly_split.py)
axp=[Fr(0)]*L
for k,cf in enumerate([1,-4*a,16*c]):
    if k*p<L: axp[k*p]=Fr(cf)
iaxp=inv(axp)
r0=[-x/p**2 for x in mul(Phi[0][2][:L],iaxp)]
r1=[-x/p**2 for x in mul(Phi[1][2][:L],iaxp)]
r2=[x-y/p**2 for x,y in zip(ia,mul(Phi[2][2][:L],iaxp))]
pa=lambda poly,S2: mul([Fr(v) for v in poly]+[Fr(0)]*(L-len(poly)),S2)
RHS=[x+y+w2 for x,y,w2 in zip(pa([1,-4*a,16*c],th(th(r0))),pa([1,-4*a,16*c],th(r1)),pa([1,-4*a,16*c],r2))]
RHS=[R-u1-w2 for R,u1,w2 in zip(RHS,pa(am[1],r0),pa(am[2],[x+y for x,y in zip(th(r0),r1)]))]
assert RHS[0]==0
X=[Fr(0)]*L
for n in range(1,L):
    val=RHS[n]+2*(2*n-1)*(a*(n-1)**2+a*(n-1)+b)*X[n-1]
    if n>=2: val-=4*c*(n-1)*(2*n-3)*(2*n-1)*X[n-2]
    X[n]=val/Fr(n**3)
lhs=[p**3*x for x in X]
rhs=[p**3*xi - sum(v) for xi,*v in zip(Xi,*[mul(Phi[0][j][:L],tau[j]) for j in range(3)])]
bad=[n for n in range(L) if lhs[n]!=rhs[n]]
print((a,b,c,p,L),'identity holds in degrees <',L,':',not bad, bad[:5])
print(' xi0^(0) integral:',all(x.denominator%p for x in X),' Xi integral:',all(x.denominator%p for x in Xi),' tau valuations ok:',all(all((t*Fr(p)**(-(3-j))).denominator%p for t in tau[j]) for j in range(3)))
