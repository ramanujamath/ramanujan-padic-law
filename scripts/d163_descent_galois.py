"""d = 163, Galois-descent route: the field F' of the Inose-curve pushforward and its roots of unity.

Rebuilds the curve Z (x, y, z in H(s), H = Q(lambda), lambda^2 = -640320) from
data/level1_section_d163_inose.json exactly as scripts/d163_beta.py does, factors the
numerators and denominators of x, y, z over H (these are the `facs` of curve_beta.gp, whose
roots are the points of F' used by the pushforward), and for each factor of degree n >= 5
searches for primes P of H (degree one, above p) at which the factor has an irreducible
factor of prime degree l with n/2 < l < n-2 and all other factor degrees prime to l.
Then Frob^k is an l-cycle, so (the factor being irreducible over H) its Galois group over H
contains A_n (Jordan).  Output: data/k2_10005_check/descent_galois.json.
"""
import json, os, sys
import cypari2

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.dirname(here)
pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9)
pari('ell = varlower("ell");')
pari(r'''toXlam(Xs, Ys, l2) = { my(s='x, lam = Mod(ell, ell^2 - l2), xi, eta, Tp, Yp, T, Yv, z, X, Y); xi = Xs*s^2; eta = Ys*s^3; Tp = xi - l2*s^2/12; Yp = eta + lam*s*Tp/2; T = Tp/(s*(1-s)); Yv = Yp/(s*(1-s)); z = Yv/(s*T); X = T/z; Y = -s/(X^2*z^3); [X, Y, z, lam] }''')

d = json.load(open(os.path.join(root, 'data/level1_section_d163_inose.json')))
pari('NN = [' + ','.join(d['N']) + ']; EE = [' + ','.join(d['E']) + '];')
pari(r'''my(s='x); Npol = sum(k=0,40, NN[k+1]*(s^k+s^(82-k))) + NN[42]*s^41;
          Epol = 1 + s^78 + sum(k=1,38, EE[k+1]*(s^k+s^(78-k))) + EE[40]*s^39;''')
pari('J = -640320^3; L2 = -640320; a4 = -L2^2/48; be = 1 - J/1728;')
pari(r'''my(s='x); if(!issquare(Epol, &SQE), error("E not square")); Y2 = Npol^3 + a4*Npol*s^4*Epol^2 + (s^2 - 2*be*s + 1)*s^5*Epol^3;
          if(!issquare(Y2, &Ynum), error("Y not square")); Xs = Npol/(s^2*Epol); Ys = Ynum/(s^3*SQE^3);''')
pari('Zc = toXlam(Xs, Ys, L2); Zx = Mod(1, ell^2 - L2)*lift(Zc[1]); Zy = Mod(1, ell^2 - L2)*lift(Zc[2]); Zz = Mod(1, ell^2 - L2)*lift(Zc[3]);')
chk = pari('simplify(lift(Zx + Zy + Zz + 1/(Zx*Zy*Zz^3) - Mod(ell, ell^2 - L2)))')
print('surface equation residual:', chk, flush=True)
pari('NF = nfinit(ell^2 - L2);')
pari(r'''facs = List(); for(i = 1, 3, my(f = lift([Zx,Zy,Zz][i]));
   foreach([numerator(f), denominator(f)], p, if(type(p) == "t_POL" && poldegree(p, 'x) > 0,
     my(A = nffactor(NF, p)); for(k = 1, #A[,1], listput(facs, A[k,1]/pollead(A[k,1]))))));
   facs = Set(Vec(facs));''')
degs = [int(x) for x in pari('vector(#facs, k, poldegree(facs[k], \'x))')]
print('factor degrees over H:', degs, flush=True)
# which factors are defined over Q (no ell)?
overQ = [int(x) for x in pari('vector(#facs, k, my(g = lift(facs[k])); poldegree(subst(g, ell, ell+1) - g, ell) < 0 || g == subst(g, ell, -ell))')]
print('factor invariant under ell -> -ell:', overQ, flush=True)

res = {'degrees': degs, 'invariant_under_conj': overQ, 'cycles': {}, 'palindromic': {}}
# palindromic factors f(s) = s^m g(s + 1/s): replace f by g for the Galois-group test
pari(r'''palg(f) = { my(n = poldegree(f), r = polrecip(f), m, g, M, v, sol);
   if(n % 2 || (r != f && r != -f), return(0));
   m = n/2;
   M = matrix(m+1, m+1, i, j, polcoef('x^m*('x + 1/'x)^(j-1), i-1));
   v = vector(m+1, i, polcoef(f, i-1))~;
   sol = matsolve(M, v); g = Pol(Vecrev(sol), 'x);
   if(simplify('x^m*subst(g, 'x, 'x+1/'x) - f) != 0, return(-1)); g }''')
targets_poly = {}
pari('isp(n) = isprime(n);')
for k, n in enumerate(degs, start=1):
    if n < 5:
        continue
    g = pari(f'palg(lift(facs[{k}]))')
    if g != 0 and g != -1:
        pari(f'GG{k} = {g};'); src = f'GG{k}'; n = n // 2; res['palindromic'][k] = True
    else:
        src = f'lift(facs[{k}])'; res['palindromic'][k] = False
    targets = [l for l in range(n // 2 + 1, n - 2) if pari.isprime(l)]
    found = None
    p = 1000
    tries = 0
    while found is None and tries < 4000:
        p = int(pari.nextprime(p + 1)); tries += 1
        if pari.kronecker(-640320 % p, p) != 1:
            continue
        r = int(pari(f'lift(sqrt(Mod({-640320 % p}, {p})))'))
        # reduce the factor at the prime ell -> r (mod p); skip if a denominator or discriminant issue
        fac = pari(f'iferr(my(g = substpol({src}, ell, {r})*Mod(1,{p})); if(poldegree(g) != {n} || poldisc(g) == 0, 0, factormod(lift(g), {p})), e, 0)')
        if fac == 0:
            continue
        dd = [int(pari.poldegree(fac[i, 0])) for i in range(int(pari.matsize(fac)[0]))]
        for l in targets:
            if dd.count(l) == 1 and all(x % l != 0 for x in dd if x != l):
                found = (p, r, l, dd); break
    res['cycles'][k] = found
    print(f'factor {k} (test degree {n}, palindromic {res["palindromic"][k]}):', 'l-cycle' if found else 'NOT FOUND', found[:3] if found else '', flush=True)

os.makedirs(os.path.join(root, 'data/k2_10005_check'), exist_ok=True)
json.dump(res, open(os.path.join(root, 'data/k2_10005_check/descent_galois.json'), 'w'), indent=1)
