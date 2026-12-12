"""Multimodular reconstruction of the Inose section P_alpha at d = 163 (alpha = (1+sqrt(-163))/2, deg 41).

X(s) = N(s) / (s^2 E(s)) on Y^2 = X^3 - (lambda^4/48) X + (s + 1/s - 2(1 - j/1728)), with
N palindromic of degree 82 and E palindromic monic of degree 78 (structure found mod one prime).
For each prime p = 1 mod stuff with (-163/p) = 1: evaluate X at ~95 values s = u0^6 (utsumi_modp.gp),
solve the linear system for (N, E) mod p, CRT, and rationally reconstruct.  Progress and the final
coefficients are written to OUT (json).
Usage: python3 d163_section_crt.py OUT [max_primes] [start: primes from start*10^18]
"""
import json, os, sys, time
import cypari2

here = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1]
MAXP = int(sys.argv[2]) if len(sys.argv) > 2 else 400
START = int(sys.argv[3]) if len(sys.argv) > 3 else 1
pari = cypari2.Pari(); pari.allocatemem(10 ** 9)
for f in ('utsumi_section.gp', 'kummer_cubic_w.gp'):
    pari(f'read("{os.path.join(here, f)}")')
pari('aa = varlower("aa");')
pari(f'read("{os.path.join(here, "utsumi_modp.gp")}")')
pari(f'read("{os.path.join(here, "..", "data", "level1_d163_kernel41.gp")}")')
pari(r'''cm_short_from(av) = { my(E0 = ellinit(av), A = -27*E0.c4, B = -54*E0.c6, f, c = 1); f = factor(gcd(numerator(A), numerator(B)))[,1]; for (i = 1, #f, my(q = f[i]); while (A % q^4 == 0 && B % q^6 == 0, A /= q^4; B /= q^6; c *= q)); [E0.j, A, B, c] }''')
pari(r'''setup_modp2(av, kp, p, D) = { my(cs = cm_short_from(av), j = cs[1], A = Mod(cs[2], p), B = Mod(cs[3], p), r = sqrt(Mod(D, p)), g, E, I, Ei, mu2, mu, rr, ss, tt); g = kernel_short(kp, cs[4]); g = Pol(apply(c -> Mod(subst(lift(c), aa, lift(r)), p), Vec(g)), 'x); E = ellinit([A, B]); I = ellisogeny(E, g); Ei = ellinit(I[1]); mu2 = (B*Ei.a4)/(A*Ei.a6); mu = sqrt(mu2); rr = I[2][1]; ss = I[2][2]; tt = I[2][3]; [[0, j, A, B, E], [mu2*rr, tt^2, mu^3*polcoef(ss, 1, 'y), tt^3]] }''')
# unknowns: N palindromic deg 82 -> n0..n41 (42); E palindromic deg 78, e0 = 1 -> e1..e39 (39)
pari(r'''solve_modp(p, npts) = {
  my(SM = setup_modp2([0,0,1,-2174420,1234136692], kp41, p, -163), pts = List(), k = 2, Mt, rhs, sol);
  while (#pts < npts, my(u0 = Mod(k, p), X = iferr(Xsect_modp(SM[1], SM[2], 41, u0), e, oo)); if (X != oo, listput(pts, [u0^6, X])); k++);
  Mt = matrix(npts, 81, i, c, my(s = pts[i][1], X = pts[i][2]);
         if (c <= 42, my(kk = c - 1); if (kk == 41, s^41, s^kk + s^(82 - kk)),
             my(kk = c - 42); -X*s^2*(s^kk + s^(78 - kk)) * if (kk == 39, 1/2, 1)));
  rhs = vectorv(npts, i, my(s = pts[i][1], X = pts[i][2]); X*s^2*(1 + s^78));
  sol = iferr(matsolve(Mt[1..81,], rhs[1..81]), e, 0);
  if (sol == 0, return(0));
  if (Mt*sol != rhs, return(-1));
  lift(sol)
}''')
primes, sols = [], []
state = {}
if os.path.exists(OUT):
    state = json.load(open(OUT)); primes = state['primes']; sols = [[int(c) for c in v] for v in state['sols']]
p = max(primes) if primes else int(pari(f'nextprime({START}*10^18)'))
prev = None
t0 = time.time()
while len(primes) < MAXP:
    p = int(pari(f'nextprime({p} + 1)'))
    if int(pari(f'kronecker(-163, {p})')) != 1 or p in primes:
        continue
    r = pari(f'solve_modp({p}, 92)')
    if r == 0 or r == -1:
        print('prime', p, 'rejected', r, flush=True); continue
    primes.append(p); sols.append([int(c) for c in r])
    if len(primes) % 4 == 0:
        M = 1
        for q in primes: M *= q
        crt = pari(f'my(P = {primes}, S = {sols}, M = prod(i=1,#P,P[i])); vector(81, c, lift(chinese(vector(#P, i, Mod(S[i][c], P[i])))))')
        rec = pari(f'my(M = {M}, C = {crt}); vector(#C, c, iferr(bestappr(Mod(C[c], M)), e, oo))')
        ok = all(str(x) != 'oo' for x in rec)
        recs = [str(x) for x in rec]
        stable = ok and prev == recs
        maxlen = max(len(s) for s in recs)
        print(f'{len(primes)} primes, {time.time() - t0:.0f}s, all reconstructed: {ok}, stable: {stable}, longest coeff {maxlen} chars', flush=True)
        json.dump({'primes': primes, 'sols': [[str(c) for c in v] for v in sols], 'rec': recs if ok else None, 'stable': stable}, open(OUT, 'w'))
        if stable:
            print('DONE', flush=True); break
        prev = recs if ok else None
