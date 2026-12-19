"""The four quadratic series of (10,3,9) other than -1/45 as genus-twisted partial averages (prop:twistedavg).
For z in {1/900, 1/10404, -1/396, -1/1123596}: enumerate the Heegner points of discriminant D on X_0(6)
(primitive [a,b,c], 6 | a, b^2-4ac = D, deduplicated by the Hauptmodul t = eta1^4 eta6^8/(eta2^8 eta3^4)),
check that they are exactly the four points of Z_z = x^{-1}(z), and compare the sign of s = sqrt(P(x)) at each
point (the sign of G^eps(., u_+), prop:cyclesplit) with the genus character chi_Delta(Q) = (Delta/n), n represented
by Q and prime to Delta, for D = Delta*d1 (Delta < 0, d1 > 0 fundamental). Also prints Cl(O_D) and whether
Delta is a square mod 24 (needed for the standard twisted theta lift on the level-24 lattice).
Result (2026-12-19): 4 points each, all on Z_z; sign(s) = -chi_Delta(Q) at all 16 points; Cl(O_D) = (Z/2)^2;
Delta = -8, -24 are squares mod 24 (r = 4, 0), Delta = -11, -59 are not (both = 13 mod 24).
Needs cypari2."""
import math, cypari2
pari = cypari2.Pari(); pari.set_real_precision(60)
CASES = [('1/900', -168, -8, 21), ('1/10404', -312, -24, 13), ('-1/396', -132, -11, 12), ('-1/1123596', -708, -59, 12)]

def heegner_points(D, amax=1200):
    pts = {}
    for a in range(6, amax, 6):
        for b in range(-a + 1, a + 1):
            if (b*b - D) % (4*a): continue
            c = (b*b - D)//(4*a)
            if math.gcd(math.gcd(a, b), c) != 1: continue
            tau = pari(f'(-({b})+sqrt({D}))/(2*{a})')
            if float(pari(f'imag({tau})')) < 0.02: continue
            t = pari(f'my(x={tau}); eta(x,1)^4*eta(6*x,1)^8/(eta(2*x,1)^8*eta(3*x,1)^4)')
            key = (round(float(pari(f'real({t})')), 12), round(float(pari(f'imag({t})')), 12))
            pts.setdefault(key, (a, b, c, t))
    return list(pts.values())

def chi(Delta, a, b, c):
    for X in range(0, 6):
        for Y in range(0, 6):
            n = a*X*X + b*X*Y + c*Y*Y
            if n > 0 and math.gcd(n, abs(Delta)) == 1: return int(pari(f'kronecker({Delta},{n})'))

ok = True
for z, D, Delta, d1 in CASES:
    assert Delta*d1 == D and math.gcd(Delta, d1) == 1
    cl = pari.quadclassunit(D)[1]
    sq = [r for r in range(24) if (r*r - Delta) % 24 == 0]
    pts = heegner_points(D)
    print(f'z={z} D={D} Delta={Delta} d1={d1} Cl={cl} #points={len(pts)} sqrt(Delta) mod 24: {sq}')
    for a, b, c, t in pts:
        x = pari(f'({t})*(1-10*({t})+9*({t})^2)/(1-9*({t})^2)^2')
        s = pari(f'(9*({t})^2-18*({t})+1)*(9*({t})^2-2*({t})+1)/((3*({t})-1)^2*(3*({t})+1)^2)')
        onZ = abs(complex(pari(f'{x}-({z})'))) < 1e-30
        sg = 1 if float(pari(f'real({s})')) > 0 else -1
        ch = chi(Delta, a, b, c)
        ok &= onZ and (sg == -ch) and len(pts) == 4
        print(f'   Q=[{a},{b},{c}]  on Z_z: {onZ}  sign(s)={sg:+d}  chi_Delta(Q)={ch:+d}')
print('all checks passed:', ok)

# The CM lattice at u_+ (rem:beyroute(c)). Level-6 lattice L = {(a,b,c)} <-> [[b,-a/6],[c,-b]], Q = 6 det = -6b^2 + ac.
# u_+ is the root of 12 tau^2 - 6 tau + 1 = 0, i.e. the vector x2 = (a,b,c) = (-6,-3,-12) (Q(x2) = 18).
def B(u, v): return -12*u[1]*v[1] + u[0]*v[2] + u[2]*v[0]
x2 = (-6, -3, -12)
e1, e2 = (1, 0, -2), (0, 1, 6)            # basis of N = L cap x2^perp (c = 6b - 2a)
assert B(x2, e1) == 0 and B(x2, e2) == 0
gram = [[B(e1, e1)//2, B(e1, e2)], [0, B(e2, e2)//2]]
print('N: Q(x e1 + y e2) =', f'{gram[0][0]} x^2 + {gram[0][1]} xy + {gram[1][1]} y^2',
      '-> N(-1) = 2*(x^2 - 3xy + 3y^2), twice the norm form of Z[omega]; class number of its genus:',
      int(pari('qfbclassno(-3)')))
