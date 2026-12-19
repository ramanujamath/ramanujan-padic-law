"""L8 companion: the archimedean law as an elliptic integral, and its relation to the higher-Green value V.

(1) By Prop. L8second, l_n = 4G v_n - 16 s_n = 4^n C(2n,n) * int_0^1 int_0^1 (yz)^(-1/2) rho^n dy dz/(1+yz),
    rho=(1-y)(1-z)/(1+yz).  Summing sum_n (6n+1) C(2n,n) u^n = (1+8u)(1-4u)^(-3/2) at u=rho/16 gives
    sum_n (6n+1) 64^-n l_n = 8 D, and the substitutions y=tan^2(a/2), z=tan^2(b/2); x=cos a, y=cos b; Landen
    c=(1-v)/(1+v) give D = int_0^1 (3-v)(3+v)^(-3/2) K(v) dv.  We check every stage numerically, and that D = log 2
    (equivalent to obs:L8arch).  Also int_0^1 (3-v)(3+v)^(-3/2) K'(v) dv = pi/3.
(2) For the ten L8 series of the catalogue, C = sum (A+Bn)(s_n - G/4 v_n) z^n is a rational multiple of
    (cBz/sqrt P(z)) V, with V the regularized higher-Green value of g3_archimedean_green.py (needs cypari2)."""
import sys, os
from mpmath import mp, mpf, quad, sqrt, log, pi, agm, catalan, binomial, nstr
mp.dps = 30
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
K = lambda v: pi/(2*agm(1, sqrt(1-v*v)))
Kp = lambda v: pi/(2*agm(1, v))
def stage1():
    # sum_n (6n+1) 64^-n l_n from the recurrence
    P = lambda n: 2*(2*n-1)*(12*n*n-12*n+4); Q = lambda n: 128*(n-1)*(2*n-3)*(2*n-1)
    v = [mpf(1), mpf(8)]; s = [mpf(0), mpf(1)]
    for n in range(2, 400):
        v.append((P(n)*v[-1]-Q(n)*v[-2])/n**3); s.append((P(n)*s[-1]-Q(n)*s[-2])/n**3)
    return sum((6*n+1)*(4*catalan*v[n]-16*s[n])/mpf(64)**n for n in range(400))
def stage2():
    f = lambda y, z: (1+(1-y)*(1-z)/(1+y*z)/2)*(1-(1-y)*(1-z)/(1+y*z)/4)**(-1.5)/(sqrt(y*z)*(1+y*z))
    return quad(f, [0, 1], [0, 1])
def stage3():
    g = lambda c: (1+2*c)/(sqrt(2*(1+c))*(2+c)**1.5)
    return 8*quad(lambda c: g(c)*Kp(c), [0, 1])
def stage4():
    return 8*quad(lambda v: (3-v)*(3+v)**-1.5*K(v), [0, 1])
if __name__ == '__main__':
    print('sum (6n+1) 64^-n l_n  =', stage1())
    print('double integral        =', stage2())
    print('8 int g(c) K\'(c) dc    =', stage3())
    print('8 int r(v) K(v) dv     =', stage4())
    print('8 log 2                =', 8*log(2))
    print('int r(v) K\'(v) dv, pi/3 =', quad(lambda v: (3-v)*(3+v)**-1.5*Kp(v), [0, 1]), pi/3)
    try:
        import importlib.util
        spec = importlib.util.spec_from_file_location('g3', os.path.join(HERE, 'g3_archimedean_green.py'))
        g3 = importlib.util.module_from_spec(spec); spec.loader.exec_module(g3)
    except Exception as e:
        print('part (2) skipped:', e); sys.exit()
    pari, AC = g3.pari, g3.AC
    pari('[G,XT]=gser(12,4,32,800); Gv=Vecrev(G); p0=lfun(-4,2)/2;')
    a, b, c = 12, 4, 32
    Pn = lambda n: 2*(2*n-1)*(a*n*n-a*n+b); Qn = lambda n: 4*c*(n-1)*(2*n-3)*(2*n-1)
    for i, (fam, z, A, B, D) in enumerate(AC.SERIES):
        if not fam.startswith('L8'): continue
        pari(f'zz={z.numerator}/{z.denominator}; qz=(()->my(q=1.*zz); for(it=1,300, q=q-(subst(XT,X,q)-zz)/subst(deriv(XT),X,q)); q)(); tz=log(qz+0.*I)/(2*Pi*I); if(imag(tz)<0,tz=conj(tz)); yz=imag(tz);')
        Vz = mpf(str(pari('real(E2(tz)+(E3(tz)-p0)/(2*Pi*yz))')).replace(' E', 'E'))
        zz = mpf(z.numerator)/z.denominator
        v = [mpf(1), mpf(2*b)]; s = [mpf(0), mpf(1)]
        for n in range(2, 3000):
            v.append((Pn(n)*v[-1]-Qn(n)*v[-2])/n**3); s.append((Pn(n)*s[-1]-Qn(n)*s[-2])/n**3)
        C = sum((A+B*n)*(s[n]-catalan/4*v[n])*zz**n for n in range(3000))
        ref = c*B*zz/sqrt(1-4*a*zz+16*c*zz*zz)
        print(i, z, (A, B), 'C =', nstr(C, 20), ' C/((cBz/sqrtP) V) =', nstr(C/(ref*Vz), 20))
