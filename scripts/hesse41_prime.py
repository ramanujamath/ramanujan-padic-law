"""Task A, step 2: the degree-41 Hesse section modulo one prime p (lambda^2 = -640320 a square mod p).
tr(Z) + T (T a 3-torsion section, (1:0:0) or (0:1:0) depending on the sign of lambda mod p) is interpolated in
s = z - lambda/2; it has the Hesse shape X = -A^2/(A~ s R1), Y = -eps A~^2/(A s R1), A~(s) = A(-s), A monic of
degree 40, R1 even of degree 40; P = s A, R = -s^2 R1 in the notation of Lemma lem:hesse.
Usage: python3 hesse41_prime.py p npoints out.json [sign of lambda: +1 (default: PARI's sqrt) or -1]"""
import json, os, sys, time
import cypari2
here = os.path.dirname(os.path.abspath(__file__)); root = os.path.join(here, '..')
pari = cypari2.Pari(); pari.allocatemem(2 * 10 ** 9)
pari('ell = varlower("ell");')
pari(f'Zc = read("{os.path.join(root, "data", "hesse41", "Z.bin")}");')
pari(f'read("{os.path.join(here, "hesse41_trace.gp")}")')
pari(f'read("{os.path.join(here, "hesse41_analyse.gp")}")')
p, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
sgn = int(sys.argv[4]) if len(sys.argv) > 4 else 1
lam = int(pari(f'lift(sqrt(Mod(-640320, {p})))'))
if sgn < 0: lam = p - lam
pari(f'p = {p}; lam = Mod({lam}, p); redZ(p, lift(lam));')
t = time.time()
pari(f'Z0 = vector({n}, i, Mod(1000 + 7*i, p)); QQ = vector({n}, i, traceat(Z0[i], p, lift(lam)));')
t1 = time.time() - t
res = pari('analyse(Z0, QQ, lam)')
code = int(res[0])
info = dict(p=p, lam=lam, lam_sign_arg=sgn, status=code, trace_s=round(t1))
if code == 4:
    info.update(eps=int(res[1]), hesse_eq=bool(res[2]), T=str(res[6]), totdeg=int(res[5]),
                A=[int(c) for c in pari(f'Vec(lift({res[3]}))')], R1=[int(c) for c in pari(f'Vec(lift({res[4]}))')])
print({k: v for k, v in info.items() if k not in ('A', 'R1')}, flush=True)
json.dump(info, open(out, 'w'))
