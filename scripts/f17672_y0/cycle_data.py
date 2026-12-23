"""prop:f72cycle and lem:f72genus (sec/families.tex): the CM points of the eleven (17,6,72) series on X_0(6)
(variable tau' = tau + 1/2), the BLY setting of the pair (tau'_z, u_+), and for the four genus-twisted series the
genus character on the Heegner points of discriminant D'.

For each series: the primitive form of tau'_z, its discriminant D', whether tau'_z is a Heegner point of level 6
(6 | a and the form of 6 tau' has the same discriminant), F_E = Q(sqrt(6|D'|)), the field k = Q(sqrt m) of W_z,
and whether sqrt(2P(z)) lies in E = Q(sqrt D', sqrt -6) (cycle setting) or not (genus-twisted).
For the twisted series: D' = Delta d_1 with Q(sqrt d_1) = Q(sqrt P(z)), the class group, chi_Delta on the primes above
2 and 3, the Heegner points of discriminant D' on X_0(6) (deduplicated by the Hauptmodul t), the sign of s = sqrt(P(x))
at each, chi_Delta(Q), and V(tau_Q) = -(1/(6 sqrt2)) G^eps(tau_Q, u_+) from the closed form (path integral), to check
V(tau_Q) = chi_Delta(Q) chi_Delta(Q_z) V(tau_z).  Also the conditions of [AE13] at level 6: Delta and d_1 squares mod 24.
Usage: python3 scripts/f17672_y0/cycle_data.py  -> data/anomalous/families/f17672_y0/cycle_data.txt
"""
import os, json, math
import cypari2
pari = cypari2.Pari(); pari.allocatemem(10**9); pari.set_real_precision(30)
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, '..', '..')
for line in [
    'et(z)=eta(z,1);', 'tt(z)=-et(2*z)*et(6*z)^5/(et(z)^5*et(3*z));',
    'E2(z)=my(q=exp(2*Pi*I*z)); 1-24*suminf(n=1, n*q^n/(1-q^n));',
    'th(z)=tt(z)*(-5*E2(z)+2*E2(2*z)-3*E2(3*z)+30*E2(6*z))/24;',
    'gg(z)=my(t=tt(z),h=th(z),N=(1-6*t)*(1-12*t)*(1-16*t+72*t^2)); 2*N*h^2/((1-72*t^2)^2*t*(1-17*t+72*t^2));',
    'E3pair(z)=my(f3=intnum(s=0,[oo,2*Pi],gg(z+I*s)*(I*s)^2*I), f2=intnum(s=0,[oo,2*Pi],gg(z+I*s)*(I*s)*I)); [-(2*Pi*I)^3/2*f3, (2*Pi*I)^2*f2];',
    'E3off(z,d)=my(H=vector(20,k,(k-1)/20),Vb=[0,0.02,0.05,0.1,0.15,0.2,0.3,0.4,0.6,0.8,1.2,2],F3(s)=gg(s)*(s-z)^2,F2(s)=gg(s)*(s-z),a3=0,a2=0); for(k=1,19,a3+=intnum(u=H[k],H[k+1],F3(z+d*u))*d; a2+=intnum(u=H[k],H[k+1],F2(z+d*u))*d); a3+=intnum(u=H[20],1,F3(z+d*u))*d; a2+=intnum(u=H[20],1,F2(z+d*u))*d; for(k=1,#Vb-1, a3+=intnum(u=Vb[k],Vb[k+1],F3(z+d+I*u))*I; a2+=intnum(u=Vb[k],Vb[k+1],F2(z+d+I*u))*I); a3+=intnum(u=2,[oo,2*Pi],F3(z+d+I*u))*I; a2+=intnum(u=2,[oo,2*Pi],F2(z+d+I*u))*I; [-(2*Pi*I)^3/2*a3, (2*Pi*I)^2*a2];',
    'POL=List(); for(c=0,8, for(d=-30,30, if(gcd(6*c,d)==1 && (c>0 || d==1), my(g=gcdext(d,-6*c)); foreach([I/sqrt(6),-2/5+I*sqrt(6)/30],u, my(w=(g[1]*u+g[2])/(6*c*u+d)); if(imag(w)>0.01, w=w-floor(real(w)); listput(POL,w); listput(POL,w-1); listput(POL,w+1))))));',
    'dseg(p,a,b)=my(t=real((p-a)*conj(b-a))/abs(b-a)^2); t=max(0,min(1,t)); abs(p-a-t*(b-a));',
    'dpath(z,d)=my(m=1.); for(i=1,#POL, my(p=POL[i]); m=min(m,dseg(p,z,z+d)); if(imag(p)>=imag(z), m=min(m,abs(real(p)-real(z)-d)))); m;',
    'bestoff(z)=my(bd=-1,bo); forstep(k=-60,60,1, my(d=k/100.+0.0037,v=dpath(z,d)); if(v>bd,bd=v;bo=d)); [bo,bd];',
    'VV(z,p0)=my(o=bestoff(z),e=E3off(z,o[1]),y=imag(z)); real(e[2]+(e[1]-p0)/(2*Pi*y));',
    'VV2(z,p0)=my(o=bestoff(z),e=E3off(z,o[1]+0.013),y=imag(z)); real(e[2]+(e[1]-p0)/(2*Pi*y));',
    'red6(z)=my(best=z,bi=imag(z),w); for(c=1,12, for(d=-40,40, if(gcd(6*c,d)==1, my(g=gcdext(d,-6*c)); w=(g[1]*z+g[2])/(6*c*z+d); if(imag(w)>bi, bi=imag(w); best=w)))); best;',
    'xx(t)=t*(1-17*t+72*t^2)/(1-72*t^2)^2;', 'ss(t)=(1-6*t)*(1-12*t)*(1-16*t+72*t^2)/(1-72*t^2)^2;',
    'p0=5/8*lfun(-3,2);',
]:
    pari(line)
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
ser = json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'families', 'f17672_y0', 'series.json')))
TAU = {'1/81': (12, 0, 5), '1/144': (12, 0, 7), '1/432': (12, 0, 11), '1/2736': (12, 0, 19), '1/24336': (12, 0, 31),
       '1/1123632': (12, 0, 59), '-1/64': (4, -4, 3), '-1/288': (12, -12, 13), '-1/864': (12, -12, 17),
       '-1/10368': (12, -12, 29), '-1/39168': (12, -12, 37)}   # tau_z (variable tau) from arch_constants.txt

def sqfree(n):
    s = 1 if n > 0 else -1; n = abs(n); r = 1; p = 2
    while p*p <= n:
        while n % (p*p) == 0: n //= p*p
        if n % p == 0: r *= p; n //= p
        p += 1
    return s*r*n

def shift_form(a, b, c):
    """form of tau' = tau + 1/2 from the form (a,b,c) of tau: a(t-1/2)^2 + b(t-1/2) + c, made primitive."""
    A, B, C = 4*a, 4*b-4*a, a-2*b+4*c
    g = math.gcd(math.gcd(A, B), C); return A//g, B//g, C//g

def genus(D, Dl, a, b, c):
    """chi_Delta(Q) = (Delta/n), n represented by Q, prime to Delta."""
    for x in range(-6, 7):
        for y in range(-6, 7):
            n = a*x*x+b*x*y+c*y*y
            if n > 0 and math.gcd(n, Dl) == 1:
                return int(pari.kronecker(Dl, n))
    raise ValueError

sq24 = {(r*r) % 24 for r in range(24)}
for r in ser:
    z = r['z']; m = r['m']
    A, B, C = shift_form(*TAU[z]); D = B*B-4*A*C
    heeg = (A % 6 == 0)
    FE = sqfree(6*abs(D)); P = pari(f'1-68*({z})+1152*({z})^2'); Psq = sqfree(int(pari(f'numerator({P})*denominator({P})')))
    two_P = sqfree(2*Psq)
    inE = two_P in (1, sqfree(-6*D))
    kind = 'cycle (sqrt(2P(z)) in E)' if inE else 'genus-twisted (sqrt(2P(z)) not in E)'
    say(f'{z:>10}: tau\'_z form [{A},{B},{C}], D\' = {D}, Heegner of level 6: {heeg}, k = Q(sqrt{m}), F_E = Q(sqrt{FE}),'
        f' Q(sqrt P(z)) = Q(sqrt{Psq}), {kind}')
    if inE or m == 1: continue
    d1 = Psq if (D % Psq == 0 and pari.isfundamental(Psq)) else None
    Dl = D // d1 if d1 else None
    if not (d1 and pari.isfundamental(Dl)):
        # d1 may need the fundamental discriminant of Q(sqrt Psq)
        d1 = int(pari.coredisc(Psq)); Dl = D // d1
    cl = pari(f'quadclassunit({D}).cyc')
    say(f'      D\' = Delta d_1 = ({Dl})({d1}); Cl(O_D\') = {cl}; Delta mod 24 = {Dl % 24} (square: {Dl % 24 in sq24}),'
        f' d_1 mod 24 = {d1 % 24} (square: {d1 % 24 in sq24})')
    chi2 = int(pari.kronecker(d1, 2)) if Dl % 2 == 0 else int(pari.kronecker(Dl, 2))
    chi3 = int(pari.kronecker(d1, 3)) if Dl % 3 == 0 else int(pari.kronecker(Dl, 3))
    say(f'      chi_Delta(p_2) = {chi2}, chi_Delta(p_3) = {chi3}  (eps(W_2), eps(W_3) = -1, -1)')
    # Heegner points of discriminant D on X_0(6): forms [a,b,c], 6 | a, b^2-4ac = D, b mod 2a reduced, dedupe by t
    pts = {}
    for a in range(6, 6*400, 6):
        for b in range(-a+1, a+1):
            if (b*b-D) % (4*a): continue
            c = (b*b-D)//(4*a)
            if math.gcd(math.gcd(a, b), c) != 1: continue
            tau = pari(f'(-({b})+sqrt({D}))/(2*{a})')
            if float(pari.imag(tau)) < 0.004: continue
            tv = pari(f'tt({tau})')
            key = round(float(pari.real(tv)), 9), round(float(pari.imag(tv)), 9)
            if key not in pts: pts[key] = (a, b, c, tau, tv)
    Az, Bz, Cz = A, B, C
    chiz = genus(D, Dl, Az, Bz, Cz)
    tauz = pari(f'(-({Bz})+sqrt({D}))/(2*{Az})'); Vz = pari(f'VV(red6({tauz}),p0)')
    sP = pari(f'sqrt({P})')
    say(f'      {len(pts)} Heegner points of discriminant {D} on X_0(6) (expected h(D\') x 1 = {pari.qfbclassno(D)}):')
    for key, (a, b, c, tau, tv) in sorted(pts.items()):
        chi = genus(D, Dl, a, b, c)
        xv = pari(f'xx({tv})'); sv = pari(f'ss({tv})')
        tr = pari(f'red6({tau})'); V = pari(f'VV({tr},p0)'); V2 = pari(f'VV2({tr},p0)')
        assert abs(float(V-V2)) < 1e-11, (float(V), float(V2))
        say(f'        [{a},{b},{c}]  x = {float(pari.real(xv)):.12g}, s/sqrt(P(z)) = {float(pari.real(sv/sP)):+.6f},'
            f' chi_Delta = {chi:+d}, V(tau_Q) = {float(V):+.12f}, chi(Q)chi(Q_z)V(tau_z) = {float(chi*chiz*Vz):+.12f}')
open(os.path.join(ROOT, 'data', 'anomalous', 'families', 'f17672_y0', 'cycle_data.txt'), 'w').write('\n'.join(out)+'\n')
