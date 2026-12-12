"""Check of the Inose route at d = 19 (about 5 s): Utsumi section -> Inose model of X_lambda -> curve on
X_lambda -> D_chi(beta).  Expected: D_chi(beta)/(y0 R(h1)(tau0)) = -40, as for the Hesse section.

Map X_lambda -> Inose (notes, Inose remark): u = -x^2 y z^3, xi = u(1-u) x z + lambda^2 u^2/12,
eta = -u(1-u) x^3 y z^5 - lambda u^2 (1-u) x z/2 satisfy
    eta^2 = xi^3 - (lambda^4/48) u^4 xi + u^5 (u^2 - 2(1 - j/1728) u + 1),   lambda^6 = j.
With X = xi/u^2, Y = eta/u^3 this is Y^2 = X^3 - (lambda^4/48) X + (u + 1/u - 2(1 - j/1728)), which is
Utsumi's F^(1) for E1 = E2 = E with s = u.
"""
import json, os
import cypari2
import mpmath as mp

here = os.path.dirname(os.path.abspath(__file__))
pari = cypari2.Pari(); pari.allocatemem(10 ** 9)
for f in ('utsumi_section.gp', 'kummer_cubic_w.gp'):
    pari(f'read("{os.path.join(here, f)}")')
pari('aa = varlower("aa"); ell = varlower("ell");')
pari(f'read("{os.path.join(here, "utsumi_modp.gp")}")')
pari(f'read("{os.path.join(here, "curve_beta.gp")}")')
pari('BW(z) = if(abs(z) < 1e-40 || abs(1-z) < 1e-40, 0., imag(polylog(2, z)) + arg(1 - z)*log(abs(z)));')
pari(r'''toOurs(S, EW, u0) = { my(E1, Eo, uu2, b4, b6, l2 = l2of(S[2]), be = 1 - S[2]/1728); E1 = ellchangecurve(EW, [1, -EW.a2/3, 0, 0]); b4 = -l2^2/48; b6 = u0^6 + 1/u0^6 - 2*be; uu2 = (E1.a6*b4)/(E1.a4*b6); [uu2, nfroots(S[1], 'x^2 - lift(uu2)), E1, ellinit([b4, b6], S[1])] }''')
pari(r'''sectionXY(S, M, d, u0) = { my(R, W, EW, k3, Pw, TT, P1); R = sect_at(S, M, d, u0); W = Wcurve(S, u0); EW = W[1]; k3 = W[2]; Pw = ellsub(EW, Wpt(S,u0,R[1],k3), Wpt(S,u0,R[2],k3)); TT = toOurs(S, EW, u0); P1 = ellchangepoint(Pw, [1, -EW.a2/3, 0, 0]); P1 = ellchangepoint(P1, [TT[2][1], 0, 0, 0]); [ellisoncurve(TT[4], P1), P1] }''')
pari(r'''Wcurve(S,u0) = { my(A=S[3],B=S[4],D, k3,k2,k1,k0); D = CUB_a1(A,B,u0,'xx)^2 - 4*CUB_a2(A,B,u0,'xx)*CUB_a0(A,B,u0,'xx); k3=polcoef(D,3,'xx); k2=polcoef(D,2,'xx); k1=polcoef(D,1,'xx); k0=polcoef(D,0,'xx); [ellinit([0,k2,0,k1*k3,k0*k3^2], S[1]), k3] }''')
pari(r'''toXlam(Xs, Ys, l2) = { my(s='x, lam = Mod(ell, ell^2 - l2), xi, eta, Tp, Yp, T, Yv, z, X, Y); xi = Xs*s^2; eta = Ys*s^3; Tp = xi - l2*s^2/12; Yp = eta + lam*s*Tp/2; T = Tp/(s*(1-s)); Yv = Yp/(s*(1-s)); z = Yv/(s*T); X = T/z; Y = -s/(X^2*z^3); [X, Y, z, lam] }''')
pari(r'''ratinterp(pts, n, m) = { my(N=#pts, Mt, k); Mt = matrix(N, n+m+2, i, c, my(s=pts[i][1], X=pts[i][2]); if(c<=n+1, s^(c-1), -X*s^(c-n-2))); k = matker(Mt); if(#k!=1, return(0)); [Pol(Vecrev(k[1..n+1,1]~),'x), Pol(Vecrev(k[n+2..n+m+2,1]~),'x)] }''')

pari('S = cm_setup(-19); M = endos(S, 5)[1];')
pari('PTS = vector(26, i, my(u0 = i+1, Z = sectionXY(S, M, 5, u0)); if(!Z[1], error("off curve")); [u0^6, lift(Z[2][1]), lift(Z[2][2])]);')
pari('RI = ratinterp(PTS, 10, 8); Xs = RI[1]/RI[2];')
pari(r'''my(D = denominator(Xs), q); if(!issquare(D/pollead(D), &q), error("denominator not a square")); SQ = q;''')
pari(r'''V = vector(#PTS, i, PTS[i][3]*subst(SQ, 'x, PTS[i][1])^3); ''')
pari(r'''Yn = polinterpolate(vector(16,i,PTS[i][1]), V[1..16]); if(vector(#PTS-16,k,subst(Yn,'x,PTS[16+k][1]) - V[16+k]) != vector(#PTS-16), error("Y interpolation")); Ys = Yn/SQ^3;''')
print('Inose equation:', pari("my(l2 = l2of(S[2])); simplify(Ys^2 - (Xs^3 - l2^2/48*Xs + ('x + 1/'x - 2*(1 - S[2]/1728))))"))
pari('Zc = toXlam(Xs, Ys, -96); Zx = Mod(1, ell^2+96)*lift(Zc[1]); Zy = Mod(1, ell^2+96)*lift(Zc[2]); Zz = Mod(1, ell^2+96)*lift(Zc[3]);')
print('surface equation:', pari('simplify(lift(Zx + Zy + Zz + 1/(Zx*Zy*Zz^3) - Mod(ell, ell^2+96)))'))
pari('default(realprecision, 60);')
v = pari('[real(curve_beta(Zx, Zy, Zz, -96, 1)[1]), real(curve_beta(Zx, Zy, Zz, -96, -1)[1])]')
mp.mp.dps = 50
f = lambda t: mp.mpf(str(t).replace(' E', 'e'))
X = json.load(open(os.path.join(here, '..', 'data', 'level1_deltaX.json')))
print('D_chi(beta)/(y0 R(h1)(tau0)) =', mp.nstr((f(v[0]) - f(v[1])) / 2 / (mp.sqrt(19) / 2 * mp.mpf(X['19']['X'])), 40))
