# Marked fibre-product cycle on E x W_3(E) over X_0(6)  (Proposition prop:markedcycle)
# E: y^2 + a1 x y + a3 y = x^3, C_3 = <(0,0)>, Y = y + (a1 x + a3)/2, Y^2 = F(x) = x^3 + (a1 x + a3)^2/4.
# X_0(6) chart: a1 = v, a3 = v + 2, marked 2-torsion T at x = e = -1.
# Prints: the W_3 image in normal form, lambda = e'/e, c, the two linear factors of
# F'(lambda x) - c^2 F(x), the discriminant, j at the degeneracy points, the extra point x1,
# and a numerical search for small relations between P1, phi_3(P1) and P1'.
from sympy import *
import mpmath as mp
v,x,y,m=symbols('v x y m')
s3=sqrt(-3)
a1,a3,e=v,v+2,Integer(-1)
F=lambda X,A1,A3: X**3+(A1*X+A3)**2/4
assert simplify(F(e,a1,a3))==0
# Velu: kernel <(0,0)>; E': y^2+a1xy+a3y=x^3-5a1a3x-a1^3a3-7a3^2, X = x + a1a3/x + a3^2/x^2
A4,A6=-5*a1*a3,-a1**3*a3-7*a3**2
b2=a1**2; b4=2*A4+a1*a3; b6=a3**2+4*A6; b8=a1**2*A6-a1*a3*A4-A4**2
psi3=factor(3*x**4+b2*x**3+3*b4*x**2+3*b6*x+b8)
print('3-division polynomial of E\':',psi3)          # rational root x_R=-a1^2/3: the kernel of the dual isogeny
xR=-a1**2/3
yR=[r for r in solve(y**2+a1*xR*y+a3*y-(xR**3+A4*xR+A6),y)][0]
X,Yn=symbols('X Yn')
mm=a1*(-1+s3)/2   # tangent slope at R
eq=expand((Yn+yR+mm*X)**2+a1*(X+xR)*(Yn+yR+mm*X)+a3*(Yn+yR+mm*X)-((X+xR)**3+A4*(X+xR)+A6))
P=Poly(eq,X,Yn).as_dict()
P={k:simplify(val) for k,val in P.items() if simplify(val)!=0}
print('normal form of W_3(E):',P)
a1p=simplify(P[(1,1)]); a3p=simplify(P[(0,1)])
assert simplify(a1p-s3*a1)==0 and simplify(a3p+s3*(a1**3-27*a3)/9)==0
ep=simplify(e+a1*a3/e+a3**2/e**2-xR)
assert simplify(F(ep,a1p,a3p))==0
lam=factor(ep/e); c=s3*(v+3)**3/9
assert simplify(c**2-lam**3)==0
print('lambda =',lam,'  c =',c)
Lm=factor(expand(a1p*lam*x+a3p-c*(a1*x+a3))); Lp=factor(expand(a1p*lam*x+a3p+c*(a1*x+a3)))
print('F\'(lambda x)-c^2F(x) = L1*L2/4 with\n  L1 =',Lm,'\n  L2 =',Lp)
print('discriminant a3^3(a1^3-27a3) =',factor(a3**3*(a1**3-27*a3)))
jj=lambda A1,A3: A1**3*(A1**3-24*A3)**3/(A3**3*(A1**3-27*A3))
print('j at v=0:',jj(0,2),'  j at v=-6:',jj(-6,-4))
x1=solve(Lp,x)[0]; print('x1 =',factor(x1),'   F(x1) =',factor(F(x1,a1,a3)))
# numerics: P1=(x1,Y1) on E, P1'=(lambda x1, c Y1) on W_3(E); search a*phi3(P1)+b*P1' torsion
mp.mp.dps=60
O=None
def add(P,Q,A):
    a1_,a2,a3_,a4,a6=A
    if P is O: return Q
    if Q is O: return P
    (u1,w1),(u2,w2)=P,Q
    if abs(u1-u2)<mp.mpf(10)**-40:
        if abs(w1+w2+a1_*u2+a3_)<mp.mpf(10)**-40: return O
        l=(3*u1**2+2*a2*u1+a4-a1_*w1)/(2*w1+a1_*u1+a3_)
    else: l=(w2-w1)/(u2-u1)
    u3=l*l+a1_*l-a2-u1-u2; return (u3,-(l+a1_)*u3-(w1-l*u1)-a3_)
def neg(P,A): return O if P is O else (P[0],-P[1]-A[0]*P[0]-A[2])
def mult(k,P,A):
    R=O; Q=P if k>0 else neg(P,A)
    for _ in range(abs(k)): R=add(R,Q,A)
    return R
def order(P,A,N):
    R=P
    for k in range(1,N+1):
        if R is O: return k
        R=add(R,P,A)
    return None
def fl(ex,vv):
    z=N(ex.subs(v,vv),80)
    return mp.mpc(str(re(z)),str(im(z)))
for vv in (Rational(1,2),Rational(7,3)):
    A1,A3=fl(a1,vv),fl(a3,vv); E1=(A1,0,A3,0,0); E2=(A1,0,A3,fl(A4,vv),fl(A6,vv))
    X1=fl(x1,vv); Y1=mp.sqrt(X1**3+(A1*X1+A3)**2/4)
    P1=(X1,Y1-(A1*X1+A3)/2); u,w_=P1
    phi=(u+A1*A3/u+A3**2/u**2, w_-(A3**2*(2*w_+A1*u+A3)/u**3+A1*A3*(A1*u+w_)/u**2+(A1*A3**2)/u**2))
    lam_,c_,a1p_,a3p_,xR_,yR_,m_=[fl(t,vv) for t in (lam,c,a1p,a3p,xR,yR,mm)]
    Xn=lam_*X1; Ynf=c_*Y1-(a1p_*Xn+a3p_)/2; P1p=(Xn+xR_,Ynf+yR_+m_*Xn)
    chk=lambda Pt,A: abs(Pt[1]**2+A[0]*Pt[0]*Pt[1]+A[2]*Pt[1]-(Pt[0]**3+A[3]*Pt[0]+A[4]))
    assert chk(phi,E2)<1e-40 and chk(P1p,E2)<1e-40
    hits=[(a,b) for a in range(-6,7) for b in range(0,7) if (a,b)!=(0,0) and order(add(mult(a,phi,E2),mult(b,P1p,E2),E2),E2,12)]
    print('v =',vv,' order(P1)<=30:',order(P1,E1,30),'  relations a*phi3(P1)+b*P1\' of order<=12, |a|,b<=6:',hits)
