"""Archimedean side of the (P3) correction: Green values at the Hecke translates T_p(tau_z), family (10,3,9).
Depletion at a Frobenius-fixed ordinary CM point z predicts, for C = 2cBz (theta Psi^flat)(z)/sqrt(P(z)) and T0 = -log_p W/p,
    C/T0 = (1 - p) + log_p Y / log_p W,     log Y = (2cBz/sqrt P(z)) * sum_{z' in T_p z, conductor p} V(z'),
with V = -G^eps/3 the signed higher Green function against the pole.  This script computes log Y at the real place
by lattice sums (g3_green_lattice.py) and tries to recognize it as a combination of logs of small primes.
Usage: python3 p3_hecke_translate.py <z> <B> <p>
"""
import sys, os, math, runpy, cmath
HERE = os.path.dirname(os.path.abspath(__file__))
GL = runpy.run_path(os.path.join(HERE, 'g3_green_lattice.py'))
def tau_of_z(z):
    Gm = runpy.run_path(os.path.join(HERE, 'g3_archimedean_green.py')); pari = Gm['pari']
    pari('[G,XT]=gser(10,3,9,400);')
    pari(f'zz={z}; qz=(()->my(q=1.*zz); for(it=1,300, q=q-(subst(XT,X,q)-zz)/subst(deriv(XT),X,q)); q)(); tz=log(qz+0.*I)/(2*Pi*I); if(imag(tz)<0,tz=conj(tz));')
    return complex(pari('tz'))
def main(z, B, p):
    from fractions import Fraction as Fr
    zf = Fr(z); c, a = 9, 10
    P = 1 - 4*a*zf + 16*c*zf*zf
    norm = 2*c*B*float(zf)/math.sqrt(float(P))
    tz = tau_of_z(z)
    pole = 0.5 + 1j/(2*math.sqrt(3)); signs = {2: -1, 3: 1, 6: -1}
    def G(t):
        # move t up by T: t -> t+1 and AL/Gamma_0(6) are handled by the lattice sum itself (it sums over the group)
        return GL['G_signed'](t, pole, 6, signs)
    g0 = G(tz)
    pts = [p*tz] + [(tz + j)/p for j in range(p)]
    vals = [G(t) for t in pts]
    print('G(z) =', g0, '  norm*V(z) = log W ? ', -norm*g0/3)
    for t, v in zip(pts, vals): print('  ', t, v, ' ratio to G(z):', v/g0)
    return g0, vals, norm
if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
