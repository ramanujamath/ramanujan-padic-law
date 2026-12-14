"""Lemma lem:tatechar: the Galois character of the Gross--Zagier pair for (10,3,9) is chi_{-3 P(z) d_z}.

For each of the 13 series sum (A+Bn) C(2n,n) u_n z^n of (10,3,9) (u_n: (n+1)^2 u_{n+1} = (10n^2+10n+3) u_n - 9 n^2 u_{n-1}),
with d_z the discriminant of the CM field K_z and P(x) = 1 - 40x + 144x^2, this script checks, from the series alone
(no modular forms, no Katz expansions, pure Python):
 (i)   the squarefree part of -3 P(z) d_z is 1 for the eight series with rational W_z, and is the m of the real
       quadratic field Q(sqrt m) containing W_z for the other five (Lemma lem:tatechar);
 (ii)  the character of the series, chi(p) with S_p == A chi(p) p (mod p^2), equals chi_{P(z) d_z}(p), and
       eps_p := u_{p-1} mod p equals chi_{-3}(p); so chi(p) eps_p = chi_{-3 P(z) d_z}(p) =: eta_p at every prime;
 (iii) at every prime p split in K_z (tau_z ordinary), the sign of thm:G3all: with X_p from S_p == A chi p + chi p^2 X_p
       (mod p^3) and pred = kappa L(tau_z) predicted by (G1_z) (log_p W_z, resp. r b_p(W_z)),
           chi(p) X_p == - eps_p eta_p pred/p   (mod p).
       By Theorem thm:wronskian and Observation obs:closed(2) (chi X_p == eps_p C) this is C == -eta_p pred/p, i.e.
       thm:G3all's sign under (G1_z).  The same congruence is also tested at the primes inert in K_z (tau_z
       supersingular), where the proof does not apply.
Usage: python3 g3_tate_character.py [PMAX]   -> data/anomalous/g3_tate_character.json
"""
import sys, os, json
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
A_, B_, C_ = 10, 3, 9
# (z, A, B, d_z = disc of K_z, W) ; W = {prime: exponent} (rational) or ('quad', m, (u, v, w), r) with W = (u+v sqrt m)/w.
# A, B from data/anomalous/fit_cm.json; W, r as in scripts/g1z_padic_check.py; d_z from lem:ALfrob and obs:G1zhigh(c).
SER = [('1/54', 1, 5, -3, {2: Fr(-1), 3: Fr(1, 2)}), ('1/100', 3, 16, -8, {2: Fr(2), 5: Fr(-1)}),
       ('-1/12', 3, 8, -4, {2: Fr(2)}), ('1/324', 13, 80, -120, {2: Fr(-2), 3: Fr(1)}),
       ('-1/108', 13, 56, -84, {2: Fr(-2), 3: Fr(2)}), ('-1/2700', 253, 1976, -228, {2: Fr(-2), 3: Fr(-4), 5: Fr(4)}),
       ('-1/24300', 2239, 22568, -372, {2: Fr(10), 3: Fr(6), 5: Fr(-8)}),
       ('1/39204', 899, 9520, -408, {2: Fr(2), 3: Fr(-5, 2), 11: Fr(1, 2)}),
       ('-1/45', 2, 7, -15, ('quad', 5, (-1, 1, 2), Fr(-4, 3))), ('1/900', 1, 7, -168, ('quad', 6, (-16, 1, 1), Fr(1, 8))),
       ('1/10404', 7, 65, -312, ('quad', 2, (71, -8, 1), Fr(1, 24))), ('-1/396', 7, 40, -132, ('quad', 33, (561, 161, 1), Fr(1))),
       ('-1/1123596', 2587, 36040, -708, ('quad', 177, (-25828210572268910247, -3411353848357787681, 1), Fr(1, 3)))]


def primes(lo, hi):
    s = bytearray([1]) * hi; s[:2] = b'\0\0'
    for i in range(2, int(hi ** .5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(lo, hi) if s[i]]


def core(n):
    """squarefree part (with sign) of a nonzero rational n."""
    n = Fr(n); k = n.numerator * n.denominator; sg = -1 if k < 0 else 1; k = abs(k); out = 1; d = 2
    while d * d <= k:
        while k % (d * d) == 0: k //= d * d
        if k % d == 0: out *= d; k //= d
        d += 1
    return sg * out * k


def kron(a, p):  # Legendre symbol (a/p) for odd p, a an integer
    a %= p
    if a == 0: return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def md(x, M):
    x = Fr(x); return x.numerator * pow(x.denominator, -1, M) % M


def sgn(x, p):
    x %= p; return 1 if x == 1 else (-1 if x == p - 1 else 0)


def run(pmax):
    out = {'series': {}, 'summary': {}}
    for z, A, B, dz, W in SER:
        zf = Fr(z); Pz = 1 - 4 * A_ * zf + 16 * C_ * zf * zf
        tw = core(-3 * Pz * dz); quad = isinstance(W, tuple)
        rec = {'d_z': dz, 'core(-3P(z)d_z)': tw, 'm_W': W[1] if quad else 1, 'twist_ok': tw == (W[1] if quad else 1),
               'chi_ok': 0, 'chi_bad': [], 'eps_ok': 0, 'eps_bad': [], 'ord_ok': 0, 'ord_bad': [], 'ss_ok': 0, 'ss_bad': [],
               'ord_eta-1': 0, 'ord_p2mod3': 0}
        bad = [zf.numerator, zf.denominator, Pz.numerator, Pz.denominator, A, B, dz]
        if quad:
            _, m, (u, v, w), r = W; bad += [m, w, u * u - m * v * v, r.numerator, r.denominator]
        else:
            bad += list(W)
        for p in primes(7, pmax):
            if any(x % p == 0 for x in bad): continue
            M = p ** 3; zz = md(zf, M)
            un = [1, 3]
            for n in range(1, p - 1):
                un.append(((A_ * n * n + A_ * n + 3) * un[n] - C_ * n * n * un[n - 1]) * pow((n + 1) ** 2, -1, M) % M)
            S, bn, zn = 0, 1, 1
            for n in range(p):
                S = (S + (A + B * n) * bn * un[n] * zn) % M
                bn = bn * 2 * (2 * n + 1) * pow(n + 1, -1, M) % M if n + 1 < p else 0; zn = zn * zz % M
            chi = [c for c in (1, -1) if (S - A * c * p) % (p * p) == 0]
            if len(chi) != 1: rec['chi_bad'].append(p); continue
            chi = chi[0]
            if chi == kron(core(Pz * dz), p): rec['chi_ok'] += 1
            else: rec['chi_bad'].append(p)
            eps = sgn(un[p - 1], p)
            if eps == kron(-3, p): rec['eps_ok'] += 1
            else: rec['eps_bad'].append(p)
            X = ((S - A * chi * p) % M // (p * p)) * chi % p          # X_p of Conjecture A
            eta = kron(tw, p)                                    # chi_{-3P(z)d_z}(p)
            if quad:                                             # pred/p == -r beta, W^(p^2-1) == 1 + p(alpha + beta sqrt m)
                P2 = p * p; w0 = md(Fr(u, w), P2); w1 = md(Fr(v, w), P2)
                mul = lambda x, y: ((x[0] * y[0] + m * x[1] * y[1]) % P2, (x[0] * y[1] + x[1] * y[0]) % P2)
                res, base, e = (1, 0), (w0, w1), P2 - 1
                while e:
                    if e & 1: res = mul(res, base)
                    base = mul(base, base); e >>= 1
                beta = (res[1] // p) % p; predp = -md(r, p) * beta % p
            else:                                                # pred/p == -sum e q_p(l)
                predp = -sum(md(e, p) * ((pow(l, p - 1, p * p) - 1) // p) for l, e in W.items()) % p
            ok = (chi * X - (-eps * eta * predp)) % p == 0
            ordinary = kron(dz, p) == 1
            key = 'ord' if ordinary else 'ss'
            if ok: rec[key + '_ok'] += 1
            else: rec[key + '_bad'].append(p)
            if ordinary and ok:
                rec['ord_eta-1'] += eta == -1; rec['ord_p2mod3'] += p % 3 == 2
        out['series'][z] = rec
        print(z, {k: (v if not isinstance(v, list) else (v[:8], len(v))) for k, v in rec.items()}, flush=True)
    S = out['series'].values()
    out['summary'] = {k: sum(r[k] for r in S) for k in ('chi_ok', 'eps_ok', 'ord_ok', 'ss_ok', 'ord_eta-1', 'ord_p2mod3')}
    out['summary'].update({k: sum(len(r[k]) for r in S) for k in ('chi_bad', 'eps_bad', 'ord_bad', 'ss_bad')})
    out['summary']['twist_ok'] = all(r['twist_ok'] for r in S); out['summary']['pmax'] = pmax
    print(out['summary'])
    return out


if __name__ == '__main__':
    pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    R = run(pmax)
    json.dump(R, open(os.path.join(HERE, '..', 'data', 'anomalous', 'g3_tate_character.json'), 'w'), indent=1)
