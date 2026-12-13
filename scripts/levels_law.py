"""Test the mod p^4 law S_p = B chi(p) p + c p^3 L(3-p, chi) on the series found by levels_scan.py.
Reads data/levels/scan_a_b_c.txt; for each rational series: chi = character of Q(sqrt(-d)), d = squarefree part of
(pi V)^2; fits c by CRT over the good primes 7 <= p < PMAX and checks it with one prime left out."""
import glob, os, re, sys, ast
from fractions import Fraction as Fr
from math import comb
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_manuscript import Lneg_modp, kron
from sympy.ntheory.modular import crt
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 110
def useq(a, b, c, K):
    u = [Fr(1), Fr(b)]
    for k in range(1, K): u.append(((a*k*k + a*k + b)*u[k] - c*k*k*u[k-1])/Fr((k+1)**2))
    return [int(comb(2*k, k)*u[k]) for k in range(K)]
def sqfree(r):
    n, d = r.numerator*r.denominator, 1
    f = sp.factorint(n); return int(sp.prod([q for q, e in f.items() if e % 2]))
def ratrec(r, M):
    a0, a1, b0, b1 = M, r, 0, 1
    while a1*a1*2 > M: q = a0//a1; a0, a1 = a1, a0 - q*a1; b0, b1 = b1, b0 - q*b1
    return Fr(a1, b1) if b1 else None
def main():
  root = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'levels')
  for f in sorted(glob.glob(os.path.join(root, 'scan_*.txt'))):
      a, b, c = map(int, re.findall(r'scan_(-?\d+)_(-?\d+)_(-?\d+)', f)[0])
      s = useq(a, b, c, PMAX + 2)
      for line in open(f):
          if not line.startswith('('): continue
          re_, y2, x0, lam, V2 = ast.literal_eval(line)
          if lam == '?': continue
          x0, lam, V2 = Fr(x0), Fr(lam), Fr(V2)
          A, B = lam.denominator, lam.numerator
          d = sqfree(V2); D = int(sp.ntheory.factor_.core(d)) if False else d
          Dfund = -d if (-d) % 4 == 1 else -4*d
          bad = set(sp.primefactors(x0.numerator*x0.denominator*A*B*d)) | {2, 3}
          res = []
          for p in sp.primerange(5, PMAX):
              if p in bad: continue
              P4 = p**4; xm = x0.numerator*pow(x0.denominator, -1, P4) % P4
              S = sum((A*k + B)*s[k]*pow(xm, k, P4) for k in range(p)) % P4
              r = (S - B*kron(Dfund, p)*p) % P4
              if r % p**3: res.append((p, None)); continue
              L = Lneg_modp(Dfund, p)
              res.append((p, (r//p**3)*pow(L, -1, p) % p if L % p else 'L0'))
          good = [(p, v) for p, v in res if isinstance(v, int)]
          fails = [p for p, v in res if v is None]
          cval = None
          if len(good) >= 4:
              ps = [p for p, _ in good]; cs = [v for _, v in good]
              M = 1
              for p in ps: M *= p
              cand = ratrec(int(crt(ps, cs)[0]), M)
              M2 = M//ps[-1]; cand2 = ratrec(int(crt(ps[:-1], cs[:-1])[0]), M2)
              if cand is not None and cand == cand2: cval = cand
          print(f'({a},{b},{c}) x0={x0} {A}k+{B} chi_{Dfund}: mod p^3 fails at {len(fails)}/{len(res)} primes; c = {cval}', flush=True)

if __name__ == '__main__': main()
