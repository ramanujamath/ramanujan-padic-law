"""(17,6,72): the CM cycle at the poles as one Heegner cycle over Q(sqrt-6).

Kubert's curve E_c: y^2+(1-c)xy-(c+c^2)y = x^3-(c+c^2)x^2 over X1(6)=X0(6), P=(0,0) of order 6.
W2: c -> -(c+1)/(9c+1) (Prop. f17672AL), W3: c -> 1/(9c) (found here: the unique Mobius map with
j(E_{W3(c)}) = j(E_c/<2P>)).  Checks, all exact:
 (1) W6 = W2 W3 fixes c_pm = -1 +- 2 sqrt2/3 (roots of 9c^2+18c+1); W2(c_+) = W3(c_+) = c_-;
     j(E_{c_pm}) = 2417472 +- 1707264 sqrt2, the two j-invariants of discriminant -24.
 (2) E_{c_+}/<2P> and E_{c_-} have the same j, and the isomorphism between them has u^2 = 36 sqrt2 - 51
     = -3 (3 - 2 sqrt2)^2, not a square in K = Q(sqrt2): the 3-isogeny lambda: E_{c_+} -> E_{c_-} is defined
     over H = Q(sqrt2, sqrt-3) (the Hilbert class field of Q(sqrt-6)), with u = (3 - 2 sqrt2) sqrt-3.
 (3) Let sigma in Gal(H/Q(sqrt-3)) be nontrivial.  Then sigma(lambda) o lambda = [-3] on E_{c_+}, i.e.
     sigma(lambda) = -dual(lambda).  sigma(lambda) o lambda is an endomorphism of degree 9 of a curve with
     CM by Z[sqrt-6], hence +-3; reduction at a prime of good reduction is injective on End, and +-3 differ
     on any point Q with 6Q != 0, so one prime decides.  Checked at the eleven primes p = 1 mod 24 below 610.
Usage: python3 f17672_pole_heegner.py   (needs cypari2)
"""
import itertools, cypari2
pari = cypari2.Pari(); pari.allocatemem(10**9)
g = lambda s: pari(s)
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

# W3 by search over small Mobius maps
g('E=ellinit([1-c,-(c+c^2),-(c+c^2),0,0]); K3=elladd(E,[0,0],[0,0]); j3=ellinit(ellisogeny(E,K3,1)).j')
found = set()
for a, b, d, e in itertools.product(range(-9, 10), repeat=4):
    if a*e - b*d == 0: continue
    m = '(%d*c+%d)/(%d*c+%d)' % (a, b, d, e)
    if g('subst(E.j,c,%s)==j3' % m) == 1: found.add(str(g('simplify(%s)' % m)))
say('(0) Mobius maps c -> w(c) with j(E_w(c)) = j(E_c/<2P>):', sorted(found))
assert found == {'1/(9*c)'}

# (1)
g('nf=nfinit(w^2-2); r=Mod(w,w^2-2); cp=-1+2*r/3; cm=-1-2*r/3')
W2 = lambda t: '(-((%s)+1)/(9*(%s)+1))' % (t, t); W3 = lambda t: '(1/(9*(%s)))' % t
assert g(W2(W3('cp')) + '==cp') == 1 and g(W2('cp') + '==cm') == 1 and g(W3('cp') + '==cm') == 1
g('Ep=ellinit([1-cp,-(cp+cp^2),-(cp+cp^2),0,0],nf); Em=ellinit([1-cm,-(cm+cm^2),-(cm+cm^2),0,0],nf)')
assert g('Ep.j==2417472+1707264*r') == 1 and g('Em.j==2417472-1707264*r') == 1
say('(1) W6 fixes c_pm = -1 +- 2sqrt2/3; W2(c_+) = W3(c_+) = c_-; j(E_pm) = 2417472 +- 1707264 sqrt2: ok')
# (2)
g('Eq=ellinit(ellisogeny(Ep,elladd(Ep,[0,0],[0,0]),1),nf)')
assert g('Eq.j==Em.j') == 1
g('u2=(Eq.c6/Em.c6)/(Eq.c4/Em.c4)')
assert g('u2==36*r-51') == 1 and g('u2==-3*(3-2*r)^2') == 1 and len(g('nfroots(nf,x^2-lift(u2))')) == 0
say('(2) E_+/<2P> = E_- over K(sqrt-3) only: u^2 = 36 sqrt2 - 51 = -3(3-2sqrt2)^2, not a square in Q(sqrt2): ok')
# (3)
g('''mk(Ef,Et,u,p)=my(Is=ellisogeny(Ef,elladd(Ef,[0,0],[0,0])),Eq=ellinit(Is[1],p),mu=1/u);
     if(Eq.c4*mu^4!=Et.c4 || Eq.c6*mu^6!=Et.c6, error("iso")); [Is[2],Eq,Et,mu]''')
g('''ap(M,P)=my(f=M[1],Eq=M[2],Et=M[3],mu=M[4],D,X,Y,SX,SY);
     if(P==[0],return([0])); D=subst(f[3],'x,P[1]); if(D==0,return([0]));
     X=subst(f[1],'x,P[1])/D^2; Y=substvec(f[2],['x,'y],P)/D^3;
     SX=(36*X+3*Eq.b2)*mu^2; SY=108*(2*Y+Eq.a1*X+Eq.a3)*mu^3;
     X=(SX-3*Et.b2)/36; [X,(SY/108-Et.a1*X-Et.a3)/2]''')
for p in [q for q in range(5, 610) if pari.isprime(q) and q % 24 == 1]:
    g('p=%d; s=sqrt(Mod(2,p)); v=sqrt(Mod(-3,p)); cp=-1+2*s/3; cm=-1-2*s/3' % p)
    g('Ep=ellinit([1-cp,-(cp+cp^2),-(cp+cp^2),0,0],p); Em=ellinit([1-cm,-(cm+cm^2),-(cm+cm^2),0,0],p)')
    # lambda (sqrt2 -> s, sqrt-3 -> v) and its sigma-conjugate (sqrt2 -> -s, sqrt-3 -> v)
    g('L=mk(Ep,Em,(3-2*s)*v,p); Ls=mk(Em,Ep,(3+2*s)*v,p)')
    res = set(); n = 0
    for _ in range(40):
        g('Q=random(Ep)')
        if g('ellmul(Ep,Q,6)') == g('[0]'): continue
        n += 1; a = g('ap(Ls,ap(L,Q))')
        res.add('+3' if a == g('ellmul(Ep,Q,3)') else ('-3' if a == g('ellmul(Ep,Q,-3)') else '?'))
    assert res == {'-3'}, (p, res)
    say('(3) p = %d: sigma(lambda) o lambda = [-3] on %d points of order not dividing 6' % (p, n))
say('So sigma(lambda) = -dual(lambda).')
open('data/anomalous/families/motz/f17672_pole_heegner.txt', 'w').write('\n'.join(out) + '\n')
