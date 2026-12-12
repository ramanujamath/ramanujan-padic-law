"""Task A, step 3: the degree-41 Hesse section at d = 163 over Q, and D_chi(beta) to high precision.
Reads data/hesse41/mod_*.json (hesse41_prime.py), CRT with centred lifts (integer coefficients, stable when one prime
is left out; the exact Hesse identity over Q then certifies them), P = s A, R = -s^2 R1; checks P^3 + P~^3 + (w0 - s^2) R P P~ = R^3 over Q (w0 = -160080);
writes data/level1_section_d163.json; factors A, R1; evaluates D_chi(beta) by Prop. hessebeta (with the common root
s = 0, Remark rem:commonroots) at PREC digits, and r = D_chi(beta)/(sqrt(40020) L(2, chi_-40020)).
Usage: python3 hesse41_reconstruct.py [PREC]"""
import glob, json, os, sys, time
import cypari2
here = os.path.dirname(os.path.abspath(__file__)); root = os.path.join(here, '..')
pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9)
PREC = int(sys.argv[1]) if len(sys.argv) > 1 else 130
mods = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(root, 'data', 'hesse41', 'mod_*.json')))]
mods = [m for m in mods if m.get('status') == 4 and m.get('hesse_eq')]
print(len(mods), 'primes with the Hesse shape and the Hesse equation mod p')
def rec(ms):
    P = [m['p'] for m in ms]; V = [m['A'] + m['R1'] for m in ms]
    return pari(f'my(P = {P}, V = {V}, M = prod(i=1,#P,P[i])); vector(#V[1], c, centerlift(chinese(vector(#P, i, Mod(V[i][c], P[i])))))')
full = rec(mods); part = rec(mods[:-1])
stable = str(full) == str(part) and 'oo' not in str(full)
print('reconstruction stable (one prime left out):', stable)
if not stable: sys.exit(1)
pari(f'C = {full}; A = Pol(C[1..41]); R1 = Pol(C[42..82]); if (pollead(A) != 1, error("A not monic")); s = \'x; P = s*A; Pm = subst(P, s, -s); R = -s^2*R1; w0 = -160080;')
print('Hesse identity over Q:', pari('P^3 + Pm^3 + (w0 - s^2)*R*P*Pm - R^3 == 0'))
print('integral coefficients:', pari('[denominator(content(A)), denominator(content(R1))]'),
      ' max digits:', pari('vecmax(apply(c -> if(c, #Str(abs(numerator(c))), 0), concat(Vec(A), Vec(R1))))'))
print('factor degrees: A', pari('my(f = factor(A)); [poldegree(f[i,1]) | i <- [1..#f~]]'),
      ' R1', pari('my(f = factor(R1)); [poldegree(f[i,1]) | i <- [1..#f~]]'), ' gcd(A, A~, R1):', pari('[poldegree(gcd(A, subst(A,s,-s))), poldegree(gcd(A, R1))]'))
json.dump({'description': 'd = 163 Hesse section (Lemma lem:hesse): P(s) = s*A(s), R(s) = -s^2*R1(s), s = z - lambda/2, w = -160080 - s^2, lambda^2 = -640320; '
                          'coefficients low -> high. Recovered as tr(Z) + T from the Inose curve Z (scripts/hesse41_*.py).',
           'P': [str(c) for c in pari('Vec(P)')][::-1], 'R': [str(c) for c in pari('Vec(R)')][::-1], 'primes': len(mods)},
          open(os.path.join(root, 'data', 'level1_section_d163.json'), 'w'), indent=1)
pari(f'default(realprecision, {PREC + 60});')
t = time.time()
for _d in (r'''BW(z) = imag(polylog(2, z)) + arg(1 - z)*log(abs(z))''', r'''B0(z) = if (abs(z) < 10^(-PREC0), 0., BW(z))''', r'''betaD(lam) = { my(pr = concat([0.], Vec(polroots(A))), rh = concat([0., 0.], Vec(polroots(R1))), p, q, rho, pp);
  p = vector(#pr, i, pr[i] + lam/2); q = vector(#p, i, lam - p[i]); rho = vector(#rh, k, rh[k] + lam/2);
  pp = (subst(P, s, -lam/2)/subst(R, s, -lam/2))^3;
  BW(pp)/3 + 3*(sum(i=1,#p, sum(j=1,#q, B0((p[i]-q[j])/p[i]))) - sum(i=1,#p, sum(k=1,#rho, B0((p[i]-rho[k])/p[i])))
    + sum(j=1,#q, sum(k=1,#rho, B0((q[j]-rho[k])/q[j])))) }'''):
    pari(_d.replace('\n', ' '))
pari(f'PREC0 = {PREC};')
pari('lam0 = sqrt(-640320); Dp = betaD(lam0); Dm = betaD(-lam0); Dchi = (Dp - Dm)/2; L = lfun(-40020, 2); r = Dchi/(sqrt(40020)*L);')
print('D(beta) computed in', round(time.time() - t), 's')
print('trivial part:', pari('exponent(Dp + Dm)*log(2)/log(10)'))
print('r =', pari(f'default(realprecision, 60); r'))
print('r - 3335/578: 10^', pari(f'default(realprecision, {PREC + 60}); round(log(abs(r - 3335/578) + 10^(-{PREC + 50}))/log(10))'))
print('Dchi/(y0 R) check uses data/level1_deltaX.json at 60 digits:', pari(f'my(X = {json.load(open(os.path.join(root, "data", "level1_deltaX.json")))["163"]["X"]}); default(realprecision, 50); Dchi/(sqrt(163)/2*X)'))
st = json.load(open(os.path.join(root, 'data', 'level1_section_d163.json')))
st.update(r=str(pari('default(realprecision, 60); r')), r_minus_3335_578_log10=str(pari(f'default(realprecision, {PREC + 60}); round(log(abs(r - 3335/578) + 10^(-{PREC + 50}))/log(10))')), prec=PREC)
json.dump(st, open(os.path.join(root, 'data', 'level1_section_d163.json'), 'w'), indent=1)
