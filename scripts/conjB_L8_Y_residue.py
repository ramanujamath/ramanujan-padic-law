"""prop:Yresidue, lem:reflect in sec/digits.tex (2026-12-19). The deformed companion of a C-family (a,b,c) through the deformed first solution.
recurrence n^3 y_n = P(n) y_{n-1} - Q(n) y_{n-2}, P(n)=2(2n-1)(a n^2-a n+b), Q(n)=4c(n-1)(2n-3)(2n-1);
r_k(w): r_{-1}=0, r_0=1, recurrence at index k+w (k>=1);  sigma_k(w)=psi_k(w)/(4c): sigma_0=0, sigma_1=(1-4w^2)/(1+w)^3, recurrence at k+w (k>=2).
 (a) lem:reflect  sigma_j(-j+e) = -(2j-1-2e)(2j+1-2e) r_{j-1}(-e)/e^3  and  r_j(-j+e) = -(j-e)^3 r_j(-e)/e^3   (symbolic a,b,c; j<=5)
 (b) prop:Yresidue exactly over Q: [w^c] f_N(w) = delta_{c0} f_N(oo) + sum_{j=1}^N z^j [e^2]((2j-1-2e)(2j+1-2e) r_{j-1}(-e) R_{N-j}(e)/(e-j)^{c+1}),
     f_N(w)=sum_{k<=N}(A+B(k+w)) z^k sigma_k(w), R_M(e)=sum_{m<=M}(A+B(m+e)) z^m r_m(e), f_N(oo)=B sum_k z^k g_k, g_0=0,g_1=-4,g_k=4a g_{k-1}-16c g_{k-2}
     (N<=10, c=0,1,2; L8 at 1/64 and (10,3,9) at 1/54)
 (c) Y = [w^1] f_{p-1} mod p from (b) agrees with the direct definition and with Y == q_2 - q_2^2/4 (L8 at 1/64, 11<=p<200)
 (d) obs: L8 at 1/64, R_{p-1}(e) == chi_{-4}(p)(6e + 34 q_2 e^2) (mod p, e^3), 11<=p<200
Usage: python3 conjB_L8_Y_residue.py"""
import sympy as sp
from fractions import Fraction as Fr
e,w,a,b,c=sp.symbols('e w a b c')
def P(N,a=a,b=b): return 2*(2*N-1)*(a*N**2-a*N+b)
def Q(N,c=c): return 4*c*(N-1)*(2*N-3)*(2*N-1)
def sig_sym(W,K,a=a,b=b,c=c):
    s=[sp.Integer(0),(1-4*W**2)/(1+W)**3]
    for n in range(2,K+1): s.append(sp.cancel((P(n+W,a,b)*s[-1]-Q(n+W,c)*s[-2])/(n+W)**3))
    return s
def r_sym(W,K,a=a,b=b,c=c):
    rr=[sp.Integer(0),sp.Integer(1)]
    for n in range(1,K+1): rr.append(sp.cancel((P(n+W,a,b)*rr[-1]-Q(n+W,c)*rr[-2])/(n+W)**3))
    return rr[1:]
def part_a():
    ok=True
    for j in range(1,6):
        lhs=sig_sym(-j+e,j)[j]; rhs=-(2*j-1-2*e)*(2*j+1-2*e)*r_sym(-e,j)[j-1]/e**3
        ok&=sp.cancel(lhs-rhs)==0
        lhs=r_sym(-j+e,j)[j]; rhs=-(j-e)**3*r_sym(-e,j)[j]/e**3
        ok&=sp.cancel(lhs-rhs)==0
    print('(a) reflection, symbolic a,b,c, j<=5:',ok)
def tay(D=3):
    # exact truncated power series over Q in one variable
    def mul(x,y): return [sum(x[i]*y[k-i] for i in range(k+1)) for k in range(D)]
    def inv(x):
        r=[Fr(0)]*D; r[0]=1/x[0]
        for n in range(1,D): r[n]=-sum(x[k]*r[n-k] for k in range(1,n+1))*r[0]
        return r
    return mul,inv
def seqs(aa,bb,cc,s,N,D,shift=0,companion=False):
    # Taylor coefficients in t of y_k(shift+s*t), k=0..N
    mul,inv=tay(D)
    def lin(u,v): return [Fr(u),Fr(v)]+[Fr(0)]*(D-2)
    def at(n): # index n+shift+s t
        Nn=lin(n+shift,s)
        Pn=mul(mul(lin(2*(2*(n+shift)-1),4*s),[Fr(aa*(n+shift)**2-aa*(n+shift)+bb),Fr((2*aa*(n+shift)-aa)*s),Fr(aa*s*s)]+[Fr(0)]*(D-3)),[Fr(1)]+[Fr(0)]*(D-1))
        Qn=mul(mul(lin(4*cc*(n+shift-1),4*cc*s),lin(2*(n+shift)-3,2*s)),lin(2*(n+shift)-1,2*s))
        return Pn,Qn,inv(mul(mul(Nn,Nn),Nn))
    if companion:
        W=lin(shift,s); y=[[Fr(0)]*D, mul(mul(lin(1,0),[Fr(1),Fr(0),Fr(-4)*s*s]+[Fr(0)]*(D-3)) if False else [Fr(1)-4*shift**2, Fr(-8*shift*s), Fr(-4*s*s)][:D], inv(mul(mul(lin(1+shift,s),lin(1+shift,s)),lin(1+shift,s))))]
        rng=range(2,N+1)
    else:
        y=[[Fr(0)]*D,[Fr(1)]+[Fr(0)]*(D-1)]; rng=range(1,N+1)
    for n in rng:
        Pn,Qn,i3=at(n); y.append(mul([u-v for u,v in zip(mul(Pn,y[-1]),mul(Qn,y[-2]))],i3))
    return y if companion else y[1:]
def part_b():
    for (aa,bb,cc,z,A,B) in [(12,4,32,Fr(1,64),1,6),(10,3,9,Fr(1,54),1,5)]:
        D=3; mul,inv=tay(D); N=12
        sig=seqs(aa,bb,cc,1,N,D,companion=True)
        f=[sum((Fr(A+B*k)*sig[k][i]+(B*sig[k][i-1] if i else 0))*z**k for k in range(N+1)) for i in range(D)]
        rp=seqs(aa,bb,cc,1,N,D); rm=seqs(aa,bb,cc,-1,N,D)
        g=[0,-4]
        for k in range(2,N+1): g.append(4*aa*g[-1]-16*cc*g[-2])
        finf=B*sum(z**k*g[k] for k in range(N+1))
        ok=True
        for cp in range(3):
            tot=finf if cp==0 else Fr(0)
            for j in range(1,N+1):
                R=[Fr(0)]*D
                for m in range(N-j+1): R=[x+y*z**m for x,y in zip(R,mul([Fr(A+B*m),Fr(B),Fr(0)],rp[m]))]
                den=[Fr(1)]+[Fr(0)]*(D-1)
                for _ in range(cp+1): den=mul(den,[Fr(-j),Fr(1),Fr(0)])
                cw=mul(mul([Fr(2*j-1),Fr(-2),Fr(0)],[Fr(2*j+1),Fr(-2),Fr(0)]),inv(den))
                tot+=z**j*mul(mul(cw,rm[j-1]),R)[2]
            ok&=(tot==f[cp])
        print('(b) family (%d,%d,%d) z=%s, N=%d, c=0,1,2 exact over Q:'%(aa,bb,cc,z,N),ok)
def ser_mod(p,D=3):
    # Taylor coefficients (mod p) of r_m(e), r_m(-e), m<p ; sigma_k(w)
    def mul(x,y): return [sum(x[i]*y[k-i] for i in range(k+1))%p for k in range(D)]
    def inv(x):
        r=[0]*D; r[0]=pow(x[0],-1,p)
        for n in range(1,D): r[n]=(-sum(x[k]*r[n-k] for k in range(1,n+1))*r[0])%p
        return r
    def lin(u,v): return [u%p,v%p]+[0]*(D-2)
    def sq(u,v,t): return [u%p,v%p,t%p]+[0]*(D-3)
    def step(n,s,y1,y2):
        Pn=mul(lin(8*(2*n-1),16*s),sq(3*n*n-3*n+1,(6*n-3)*s,3))
        Qn=mul(mul(lin(128*(n-1),128*s),lin(2*n-3,2*s)),lin(2*n-1,2*s))
        x=lin(n,s); return mul([(u-v)%p for u,v in zip(mul(Pn,y1),mul(Qn,y2))],inv(mul(mul(x,x),x)))
    out={}
    for s in (1,-1):
        rr=[[0]*D,[1]+[0]*(D-1)]
        for n in range(1,p): rr.append(step(n,s,rr[-1],rr[-2]))
        out[s]=rr[1:]
    sg=[[0]*D,mul(sq(1,0,-4),inv([1,3,3][:D]+[0]*(D-3)))]
    for n in range(2,p): sg.append(step(n,1,sg[-1],sg[-2]))
    return out,sg,mul,inv,lin
def part_cd():
    okc=okd=n=0
    for p in sp.primerange(11,200):
        (rr,sg,mul,inv,lin)=ser_mod(p); z=pow(64,-1,p); A,B=1,6
        Ydir=sum(((B*sg[k][0]+(A+B*k)*sg[k][1])*pow(z,k,p)) for k in range(p))%p
        Racc=[[0,0,0]]
        for m in range(p): Racc.append([(x+y*pow(z,m,p))%p for x,y in zip(Racc[-1],mul(lin(A+B*m,B),rr[1][m]))])
        Y=0
        for j in range(1,p):
            cw=mul(mul([(2*j-1)%p,-2%p,0],[(2*j+1)%p,-2%p,0]),inv(mul(lin(-j,1),lin(-j,1))))
            Y+=pow(z,j,p)*mul(mul(cw,rr[-1][j-1]),Racc[p-j])[2]
        Y%=p; q=(pow(2,p-1,p*p)-1)//p%p; chi=1 if p%4==1 else -1
        n+=1; okc+=(Y==Ydir==(q-q*q*pow(4,-1,p))%p)
        okd+=(Racc[p]==[0,6*chi%p,34*chi*q%p])
    print('(c) residue formula = direct Y = q-q^2/4 mod p: %d/%d primes 11<=p<200'%(okc,n))
    print('(d) R_{p-1}(e) == chi(6e+34 q e^2) mod p: %d/%d'%(okd,n))
if __name__=='__main__':
    part_a(); part_b(); part_cd()
