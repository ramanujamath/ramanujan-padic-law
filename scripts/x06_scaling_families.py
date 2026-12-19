# Scaling families W = {x' = lam*x + beta} on E_v x E'_V over X_0(6) (prop:scalingnogo, prop:level12mellit).
# E_v : Y^2 = F(x) = x^3 + (v x + v + 2)^2/4          (normal form of prop:markedcycle, Y = y + (a1 x + a3)/2)
# E'_V: Y'^2 = G(x') (Velu quotient by <(0,0)>, model of the "marked cycle over Q" paragraph)
# A family is (W, f = Y' - c Y), c^2 = lam^3; on W, f*(Y'+cY) = q(x) := G(lam x + beta) - lam^3 F(x), deg q <= 2.
# The extra divisor of f lies over the roots of q; the family degenerates where q == 0 (an isomorphism E -> E').
# Part 1: exhaustive search of families over Qbar(v) whose roots of q are at torsion abscissae.
# Part 2: the defect-free families, their degeneracy loci and the square class of lam (the twist).
import itertools
from sympy import *
v,x,lam,beta,s=symbols('v x lam beta s')
a1,a3=v,v+2
A4,A6=-5*a1*a3,-a1**3*a3-7*a3**2
F=lambda X: X**3+(a1*X+a3)**2/4
G=lambda X: X**3+A4*X+A6+(a1*X+a3)**2/4
xR=-v**2/3
c2G=Poly(G(x),x).coeff_monomial(x**2)
x6p=factor(G(xR)/(xR-(2*v+3))**2-c2G-(2*v+3)-xR)
assert G(2*v+3).expand()==0 and F(-1).expand()==0
# torsion abscissae over Qbar(v): E(Qbar(v))_tors = E'(Qbar(v))_tors = Z/6 (universal curves over X_0(6))
Etor={'T':-1,'P3':0,'T+P3':v+2}
Eptor={"T'":2*v+3,"P3'":xR,"T'+P3'":x6p}
print("x'(T'+P3') =",x6p)
conds={}
for n,a in Etor.items(): conds['E:'+n]=expand(numer(together(G(lam*a+beta)-lam**3*F(a))))   # root at a
for n,b in Eptor.items(): conds["E':"+n]=expand(numer(together(G(b)-lam**3*F((b-beta)/lam)))) # root mapping to b
conds['match T->T\'']=beta-(2*v+3)-lam
def issquare_class(e):
    # True iff e is a constant times a square in Qbar(v)
    return all(m%2==0 for f,m in factor_list(numer(together(e)))[1] if f.has(v)) and \
           all(m%2==0 for f,m in factor_list(denom(together(e)))[1] if f.has(v))
print("\n--- Part 1a: two roots at torsion abscissae ---")
for n1,n2 in itertools.combinations(list(conds),2):
    R=resultant(conds[n1],conds[n2],beta)
    if R==0: print(f'{n1} & {n2}: dependent'); continue
    rep=[]
    for f,m in factor_list(R)[1]:
        if not f.has(lam): continue
        d=Poly(f,lam).degree()
        if d==1:
            L=solve(f,lam)[0]
            if L!=0: rep.append(('rational lam',factor(L),'square class' if issquare_class(L) else 'not a square'))
        else:
            D=factor_list(discriminant(f,lam))[1]
            odd=[g for g,e in D if e%2 and g.has(v)]
            if odd: rep.append((f'deg {d}: disc not a square',))
            else:
                # remaining case: Kummer cubic lam^3 = h(v)
                P=Poly(f,lam); h=-P.coeff_monomial(1)/P.coeff_monomial(lam**3)
                assert d==3 and P.coeff_monomial(lam**2)==0 and P.coeff_monomial(lam)==0
                hf=factor(h); cube=all(m%3==0 for g,m in factor_list(numer(together(h)))[1]+factor_list(denom(together(h)))[1] if g.has(v))
                rep.append((f'lam^3 = {hf}', 'cube' if cube else 'not a cube'))
    print(f'{n1} & {n2}:',rep)
qx=expand(numer(together(G(lam*x+beta)-lam**3*F(x)))); Pq=Poly(qx,x); assert Pq.degree()==2
k=Pq.coeff_monomial(x**2); Bk=[b for b in solve(k,beta)][0]
print("\n--- Part 1b: q linear (k = 0, beta =",factor(Bk),") with a root at a torsion abscissa ---")
for n,cnd in conds.items():
    e=factor(numer(together(cnd.subs(beta,Bk))))
    for f,m in factor_list(e)[1]:
        if f.has(lam):
            d=Poly(f,lam).degree()
            if d==1:
                L=solve(f,lam)[0]; print(' ',n,': lam =',factor(L),'square class' if issquare_class(L) else 'not a square')
            else:
                odd=[g for g,ee in factor_list(discriminant(f,lam))[1] if ee%2 and g.has(v)]
                print(' ',n,f': deg {d}, disc not a square' if odd else f': deg {d} CHECK')
ml=Poly(numer(together(qx.subs(beta,Bk))),x).coeff_monomial(x)
print("  q constant (Mellit type): lam =",[factor(t) for t in solve(ml,lam) if t!=0],"(lam^2 = c4'/c4, not a square class)")
print("\n--- Part 1c: double root at a torsion abscissa of E ---")
for n,a in Etor.items():
    R=resultant(qx.subs(x,a),diff(qx,x).subs(x,a),beta)
    for f,m in factor_list(R)[1]:
        if f.has(lam):
            d=Poly(f,lam).degree()
            if d==1:
                L=solve(f,lam)[0]
                if L!=0: print(' ',n,': lam =',factor(L),'square class' if issquare_class(L) else 'not a square')
            else:
                odd=[g for g,ee in factor_list(discriminant(f,lam))[1] if ee%2 and g.has(v)]
                print(' ',n,f': deg {d}, disc not a square' if odd else f': deg {d} CHECK')
print("\n--- Part 1d: roots at the conjugate pair of other 2-torsion abscissae ---")
a2=(v+2)*(-(v-2)+s)/8; a3_=(v+2)*(-(v-2)-s)/8
b2=(-(v**2+8*v+12)+(v-6)*s)/8; b3=(-(v**2+8*v+12)-(v-6)*s)/8
red=lambda e: factor(rem(numer(together(expand(e))),s**2-(v-6)*(v+2),s)/denom(together(expand(e))))
assert red(F(a2)*64)==0 and red(G(b2)*64)==0
pairs=[]
for (B2,B3) in [(b2,b3),(b3,b2)]:
    L=factor(cancel((B2-B3)/(a2-a3_))); B=red(B2-L*a2)
    pairs.append((factor(L),factor(B))); print('  lam =',factor(L),' beta =',factor(B),' square class' if issquare_class(L) else ' not a square')
h=factor(numer(together(diff(F(x),x)**2/(4*F(x))-Poly(F(x),x).coeff_monomial(x**2)-2*x+1)))
print("  (halving T: numerator of x(2P)+1 =",h,"; its roots -1 +- sqrt(v+3) generate the same twist as lam = v+3)")

print("\n--- Part 2: the families with torsion defect ---")
def jE(vv):
    b2=vv**2; b4=vv*(vv+2); b6=(vv+2)**2; b8=-vv**2*0+0-0+0-0  # a2=a4=a6=0
    b8=-0; c4=b2**2-24*b4; Dl=-b2**2*b8-8*b4**3-27*b6**2+9*b2*b4*b6
    return c4**3/Dl
fams=[('double root at T, lam = v+3',v+3,3*(v+2)),
      ('double root at T, lam = -(v+3)',-(v+3),v),
      ('k=0 and T->T\'',(v**2+24*v+36)/(v**2-12),2*v**2*(v+2)/(v**2-12))]+[('pair {T2,T3}->{T2\',T3\'}',L,B) for L,B in pairs]
for name,L,B in fams:
    q=factor(numer(together(G(L*x+B)-L**3*F(x))))
    cf=Poly(numer(together(G(L*x+B)-L**3*F(x))),x).all_coeffs()
    g=cf[0]
    for c in cf[1:]: g=gcd(g,c)
    print(f'\n {name}: lam = {factor(L)}, beta = {factor(B)}')
    print('   q =',q)
    pts=[]
    for f,m in factor_list(numer(together(g)))[1]:
        if f.has(v):
            for r in Poly(f,v).nroots(n=20):
                if min(abs(r-c) for c in (6,-2,-3))<1e-12: continue
                pts.append((r,N(jE(r),12)))
    print('   degeneracy away from the cusps 6,-2,-3,oo (v, j):',pts)
    print('   twist: lam mod squares ->',factor(L))
# check of the divisor of f for the two one-pole families at a random fibre: f has a zero of total order 4 at the node(s)
print('\nPart 3: divisor check at v = 5 for lam = v+3 (zeros of f over x = -1 have total order 4)')
vv=Rational(5); L=vv+3; B=3*(vv+2)
Fv=lambda X: X**3+(vv*X+vv+2)**2/4; Gv=lambda X: X**3-5*vv*(vv+2)*X-vv**3*(vv+2)-7*(vv+2)**2+(vv*X+vv+2)**2/4
t=symbols('t')   # x = -1 + t^2
Yser=sqrt(series(Fv(-1+t**2),t,0,12).removeO()); Ypser=sqrt(series(Gv(L*(-1+t**2)+B),t,0,12).removeO())
for sgn in (1,-1):
    ff=series(sgn*Ypser-L**Rational(3,2)*Yser,t,0,8)
    print('  branch',sgn,': leading term of f =',ff.removeO().as_ordered_terms()[-1] if ff.removeO()!=0 else 0)
