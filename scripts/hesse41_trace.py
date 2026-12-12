"""Task A, step 1: the trace of the Inose curve Z on the z-fibration of X_lambda, modulo p.
For z0 in F_p, the fibre z = z0 is the cubic F = X^2 Y + X Y^2 + Z^3 - w X Y Z (X = x z, Y = y z, w = z0(lambda - z0)),
with the flex O = (1:-1:0) as origin. Z meets it in the roots u of num(z) - z0 den(z) (degree 122); we add the
122 points (Galois orbits over F_p summed in F_{p^k}). The result Q(z0) is the value at z0 of the section
tr(Z) = (+-) S + torsion. Then X(Q) is interpolated as a rational function of z by rational reconstruction.
Usage: python3 hesse41_trace.py p npoints out.json"""
import json, os, sys, time
import cypari2
here = os.path.dirname(os.path.abspath(__file__)); root = os.path.join(here, '..')
pari = cypari2.Pari(); pari.allocatemem(2 * 10 ** 9)
pari('ell = varlower("ell");')
pari(f'Zc = read("{os.path.join(root, "data", "hesse41", "Z.bin")}");')
pari(f'read("{os.path.join(here, "hesse41_trace.gp")}")')
if __name__ == '__main__':
    p, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    lam = int(pari(f'lift(sqrt(Mod(-640320, {p})))'))
    pari(f'redZ({p}, {lam});')
    t = time.time()
    pts = []
    for i in range(n):
        z0 = 1000 + 7 * i
        Q = pari(f'traceat(Mod({z0}, {p}), {p}, {lam})')
        pts.append((z0, [int(pari(f'lift({c})')) for c in Q]))
        if i == 0: print('first point', round(time.time() - t, 2), 's', pts[0], flush=True)
    print(n, 'points in', round(time.time() - t), 's', flush=True)
    json.dump({'p': p, 'lam': lam, 'pts': pts}, open(out, 'w'))
