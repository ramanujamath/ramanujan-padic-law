"""Task A, step 0: the d = 163 Inose curve Z on X_lambda, exactly, saved for the trace computation.
Reads data/level1_section_d163_inose.json (N, E), builds Y by the exact square root, pulls back to
x, y, z in Q(lambda)(u), lambda^2 = -640320, checks the surface equation, writes data/hesse41/Z.bin
(a vector [Zx, Zy, Zz] of rational functions in 'x with t_POLMOD coefficients mod ell^2 + 640320)."""
import json, os, time
import cypari2
here = os.path.dirname(os.path.abspath(__file__)); root = os.path.join(here, '..')
pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9)
pari('ell = varlower("ell");')
d = json.load(open(os.path.join(root, 'data', 'level1_section_d163_inose.json')))
pari(f"SOL = [{','.join(d['N'] + d['E'][1:])}];")
pari(r'''my(s='x); Npol = sum(k=0,40, SOL[k+1]*(s^k+s^(82-k))) + SOL[42]*s^41;
 Epol = 1 + s^78 + sum(k=1,38, SOL[42+k]*(s^k+s^(78-k))) + SOL[81]*s^39;''')
pari('J = -640320^3; L2 = -640320; a4 = -L2^2/48; be = 1 - J/1728;')
t = time.time()
print(pari(r'''my(s='x, Y2); if(!issquare(Epol, &SQE), error("E"));
 Y2 = Npol^3 + a4*Npol*s^4*Epol^2 + (s^2 - 2*be*s + 1)*s^5*Epol^3;
 if(!issquare(Y2, &Ynum), error("Y")); [poldegree(SQE), poldegree(Ynum)]'''), round(time.time() - t), 's')
pari(r'''toXlam(Xs, Ys, l2) = { my(s='x, lam = Mod(ell, ell^2 - l2), xi, eta, Tp, Yp, T, Yv, z, X, Y);
 xi = Xs*s^2; eta = Ys*s^3; Tp = xi - l2*s^2/12; Yp = eta + lam*s*Tp/2; T = Tp/(s*(1-s)); Yv = Yp/(s*(1-s));
 z = Yv/(s*T); X = T/z; Y = -s/(X^2*z^3); [X, Y, z] }''')
pari(r'''Xs = Npol/('x^2*Epol); Ys = Ynum/('x^3*SQE^3); Zc = toXlam(Xs, Ys, L2);''')
print('surface eq:', pari('simplify(lift(Zc[1] + Zc[2] + Zc[3] + 1/(Zc[1]*Zc[2]*Zc[3]^3) - Mod(ell, ell^2 - L2)))'))
print('degrees:', pari('vector(3,i,[poldegree(numerator(Zc[i])), poldegree(denominator(Zc[i]))])'))
pari(f'writebin("{os.path.join(root, "data", "hesse41", "Z.bin")}", Zc)')
