"""From the reconstructed Inose section at d = 163 to D_chi(beta) on X_lambda.

Input: json files written by d163_section_crt.py (one or several; their primes are merged).
Steps: CRT + rational reconstruction of (N, E); X(s) = N/(s^2 E); Y(s) = Yn/(s^3 sqrt(E)^3) with Yn the
exact square root of N^3 + a4 N s^4 E^2 + (s^2 - 2 beta s + 1) s^5 E^3; check the Inose equation;
pull back to x, y, z on X_lambda (lambda^2 = -640320) and check x + y + z + 1/(x y z^3) = lambda;
then D(beta) for both embeddings lambda -> +-lambda (curve_beta.gp) and the ratio D_chi(beta)/(y0 R(h1)(tau0)).
Usage: python3 d163_beta.py out.json in1.json [in2.json ...]
"""
import json, os, sys, time
import cypari2
import mpmath as mp

here = os.path.dirname(os.path.abspath(__file__))
pari = cypari2.Pari(); pari.allocatemem(3 * 10 ** 9)
pari('ell = varlower("ell");')
pari(f'read("{os.path.join(here, "curve_beta.gp")}")')
pari('BW(z) = if(abs(z) < 1e-40 || abs(1-z) < 1e-40, 0., imag(polylog(2, z)) + arg(1 - z)*log(abs(z)));')
pari(r'''toXlam(Xs, Ys, l2) = { my(s='x, lam = Mod(ell, ell^2 - l2), xi, eta, Tp, Yp, T, Yv, z, X, Y); xi = Xs*s^2; eta = Ys*s^3; Tp = xi - l2*s^2/12; Yp = eta + lam*s*Tp/2; T = Tp/(s*(1-s)); Yv = Yp/(s*(1-s)); z = Yv/(s*T); X = T/z; Y = -s/(X^2*z^3); [X, Y, z, lam] }''')


def merged(files):
    P, S = [], []
    for f in files:
        st = json.load(open(f))
        for p, v in zip(st['primes'], st['sols']):
            if p not in P:
                P.append(p); S.append([int(c) for c in v])
    return P, S


def reconstruct(P, S):
    M = 1
    for q in P: M *= q
    crt = pari(f'my(P = {P}, S = {S}); vector(81, c, lift(chinese(vector(#P, i, Mod(S[i][c], P[i])))))')
    rec = pari(f'my(M = {M}, C = {crt}); vector(#C, c, iferr(bestappr(Mod(C[c], M)), e, oo))')
    return rec


if __name__ == '__main__':
    out = sys.argv[1]
    P, S = merged(sys.argv[2:])
    print(len(P), 'primes', flush=True)
    rec = reconstruct(P, S)
    if any(str(x) == 'oo' for x in rec):
        print('reconstruction incomplete'); sys.exit(1)
    pari(f'SOL = {rec};')
    pari(r'''my(s='x); Npol = sum(k=0,40, SOL[k+1]*(s^k+s^(82-k))) + SOL[42]*s^41; Epol = 1 + s^78 + sum(k=1,38, SOL[42+k]*(s^k+s^(78-k))) + SOL[81]*s^39;''')
    j = -640320 ** 3
    pari(f'J = {j}; L2 = -640320; a4 = -L2^2/48; be = 1 - J/1728;')
    # check against one more prime not used
    ok_sq = pari(r'''my(s='x, sqE = if(issquare(Epol, &sq), sq, 0), Y2); if(sqE == 0, [0], Y2 = Npol^3 + a4*Npol*s^4*Epol^2 + (s^2 - 2*be*s + 1)*s^5*Epol^3; if(issquare(Y2, &Yn), Ynum = Yn; SQE = sqE; [1, poldegree(Yn)], [2]))''')
    print('E square, Y square:', ok_sq, flush=True)
    if int(ok_sq[0]) != 1:
        sys.exit(1)
    pari(r'''Xs = Npol/('x^2*Epol); Ys = Ynum/('x^3*SQE^3);''')
    print('Inose equation:', pari('simplify(Ys^2 - (Xs^3 + a4*Xs + (\'x + 1/\'x - 2*be)))'), flush=True)
    pari('Zc = toXlam(Xs, Ys, L2); Zx = Mod(1, ell^2 - L2)*lift(Zc[1]); Zy = Mod(1, ell^2 - L2)*lift(Zc[2]); Zz = Mod(1, ell^2 - L2)*lift(Zc[3]);')
    print('surface equation:', pari('simplify(lift(Zx + Zy + Zz + 1/(Zx*Zy*Zz^3) - Mod(ell, ell^2 - L2)))'), flush=True)
    degs = pari('vector(3, i, my(f = lift([Zx,Zy,Zz][i])); [poldegree(numerator(f),\'x), poldegree(denominator(f),\'x)])')
    print('degrees of x, y, z:', degs, flush=True)
    json.dump({'N': [str(c) for c in rec[:42]], 'E': [str(c) for c in rec[42:]], 'primes': len(P)},
              open(out, 'w'))
    pari('default(realprecision, 60);')
    t0 = time.time()
    res = pari('CBp = curve_beta(Zx, Zy, Zz, L2, 1); CBm = curve_beta(Zx, Zy, Zz, L2, -1); [real(CBp[1]), real(CBm[1])]')
    print('beta computed in', round(time.time() - t0), 's', flush=True)
    print('residue types:', pari('Set(concat(vector(#CBp[4], k, CBp[4][k][2]), vector(#CBm[4], k, CBm[4][k][2])))'), flush=True)
    mp.mp.dps = 50
    f = lambda v: mp.mpf(str(v).replace(' E', 'e'))
    Dp, Dm = f(res[0]), f(res[1])
    X = json.load(open(os.path.join(here, '..', 'data', 'level1_deltaX.json')))
    R163 = mp.mpf(X['163']['X'])
    Dchi = (Dp - Dm) / 2
    print('trivial part', mp.nstr((Dp + Dm) / 2, 5))
    print('D_chi(beta)/(y0 R(h1)(tau0)) =', mp.nstr(Dchi / (mp.sqrt(163) / 2 * R163), 45))
    st = json.load(open(out)); st.update({'Dchi': str(Dchi), 'ratio': str(Dchi / (mp.sqrt(163) / 2 * R163))})
    json.dump(st, open(out, 'w'))
