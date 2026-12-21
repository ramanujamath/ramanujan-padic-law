"""(17,6,72): the threefold lifting the Atkin-Lehner involution W2 of X0(6).

S: Kubert's elliptic surface y^2+(1-c)xy-(c+c^2)y = x^3-(c+c^2)x^2 over X1(6)=X0(6),
P=(0,0) of order 6, T=3P=(c,c^2).  w(c) = -(c+1)/(9c+1) is W2.
Checks:
 (1) j(E_{w(c)}) = j(E_c/<T>) (Velu), w is an involution permuting the cusps 0,-1,-1/9,oo;
     the fixed points of w are the roots of 9c^2+2c+1 (CM by Z[sqrt-2]).
 (2) Point counts on Z = S x_{P^1,w} S:
     U(p) = sum_{a in F_p, smooth} a_p(E_a)^2
     V(p) = sum_{a in F_{p^2}, a^p = w(a), smooth} a_{p^2}(E_a)
     with a_p(f) for f = (eta1 eta2 eta3 eta6)^2 = 6.4.a.a.
     Expected: U = p^2-3p-4-a_p(f); V = p^2+p+a_p(f).  The stalk trace of Frob o swap on
     H^1(E_a) (x) H^1(E_{wa}) is -a_{p^2}(E_a) (Koszul sign), so Tr(Frob o swap | H^1_!) = +a_p(f):
     the swap acts on the 6.4.a.a part by +1, and tau'(s,t) = (t,-s) acts by -1.
Usage: python3 f17672_al_quotient.py [primes...]
"""
import sys, sympy as sp
sys.path.insert(0, '/home/claude/work')
import sys
def eta_coeffs(N):
    # (eta1 eta2 eta3 eta6)^2 = q * prod (1-q^n)^2(1-q^2n)^2(1-q^3n)^2(1-q^6n)^2
    s=[0]*(N+1); s[0]=1
    for d in (1,2,3,6):
        for n in range(1,N//d+1):
            for _ in range(2):
                for k in range(N,d*n-1,-1): s[k]-=s[k-d*n]
    return [0]+s[:N]
AP=eta_coeffs(200)
def nonres(p):
    for n in range(2,p):
        if pow(n,(p-1)//2,p)==p-1: return n
class F2:
    def __init__(s,p): s.p=p; s.n=nonres(p)
    def mul(s,x,y):
        p=s.p; return ((x[0]*y[0]+s.n*x[1]*y[1])%p,(x[0]*y[1]+x[1]*y[0])%p)
    def add(s,x,y): return ((x[0]+y[0])%s.p,(x[1]+y[1])%s.p)
    def pw(s,x,e):
        r=(1,0)
        while e:
            if e&1: r=s.mul(r,x)
            x=s.mul(x,x); e>>=1
        return r
    def inv(s,x): return s.pw(x,s.p*s.p-2)
    def frob(s,x): return (x[0],(-x[1])%s.p)
def count2(K,cc):
    # #E_c(F_{p^2}) for Kubert form
    p=K.p; one=(1,0)
    b=K.add(cc,K.mul(cc,cc)); a1=K.add(one,((-cc[0])%p,(-cc[1])%p)); a3=((-b[0])%p,(-b[1])%p); a2=a3
    n=1; e=(p*p-1)//2
    for x0 in range(p):
        for x1 in range(p):
            X=(x0,x1); X2=K.mul(X,X)
            R=K.add(K.mul((4,0),K.add(K.mul(X2,X),K.mul(a2,X2))), K.pw(K.add(K.mul(a1,X),a3),2))
            if R==(0,0): n+=1
            else: n+= 2 if K.pw(R,e)==(1,0) else 0
    return n
def count1(p,cc):
    b=(cc+cc*cc)%p; a1=(1-cc)%p; a3=(-b)%p; a2=a3; n=1
    for x in range(p):
        R=(4*(x**3+a2*x*x)+(a1*x+a3)**2)%p
        n+= 1 if R==0 else (2 if pow(R,(p-1)//2,p)==1 else 0)
    return n
def run(p):
    K=F2(p)
    cusps=lambda a: a==(0,0) or a==(p-1,0) or K.add(K.mul((9,0),a),(1,0))==(0,0)
    U=0
    for a in range(p):
        if a in (0,p-1) or (9*a+1)%p==0: continue
        ap=p+1-count1(p,a); U+=ap*ap
    V=0; nV=0
    for a0 in range(p):
        for a1_ in range(p):
            a=(a0,a1_)
            if cusps(a): continue
            # w(a)=-(a+1)/(9a+1)
            wa=K.mul(((-a0-1)%p,(-a1_)%p),K.inv(K.add(K.mul((9,0),a),(1,0))))
            if K.frob(a)!=wa: continue
            nV+=1; V+= p*p+1-count2(K,a)
    return U,V,nV
def symbolic():
    c=sp.symbols('c'); b=c+c**2; a1,a2,a3=1-c,-b,-b
    def invs(a1,a2,a3,a4,a6):
        b2=a1**2+4*a2; b4=2*a4+a1*a3; b6=a3**2+4*a6
        b8=a1**2*a6+4*a2*a6-a1*a3*a4+a2*a3**2-a4**2
        c4=b2**2-24*b4; D=-b2**2*b8-8*b4**3-27*b6**2+9*b2*b4*b6
        return c4, sp.factor(D)
    c4,D=invs(a1,a2,a3,0,0)
    b2=a1**2+4*a2; v=-c**3; w=c*v     # Velu, kernel T=(c,c^2): g^x_T=-c^3
    A4=-5*v; A6=-b2*v-7*w
    c4p,Dp=invs(a1,a2,a3,A4,A6)
    wc=-(c+1)/(9*c+1)
    print('Delta(E) =',D,'  Delta(E/<T>) =',Dp)
    print('j(E_w(c)) - j(E_c/<T>) =',sp.simplify(sp.cancel((c4**3/D).subs(c,wc))-sp.cancel(c4p**3/Dp)))
    print('w(w(c)) =',sp.simplify(wc.subs(c,wc)),'; fixed points:',sp.solve(sp.Eq(wc,c),c))
if __name__=='__main__':
    symbolic()
    ps=[int(s) for s in sys.argv[1:]] or [5,7,11,13,17,19,23,29,31]
    print('p a_p(f) U V  U-(p^2-3p-4-a_p)  V-(p^2+p+a_p)')
    for p in ps:
        U,V,nV=run(p); print(p,AP[p],U,V,U-(p*p-3*p-4-AP[p]),V-(p*p+p+AP[p]),flush=True)
