"""(G3) for (10,3,9) at primes inert in K_z: the finite-sum side, and the double zero of the Hasse polynomial.

For each of the 13 series sum (A+Bn) C(2n,n) u_n z^n of (10,3,9) and each prime p inert in K_z (tau_z supersingular),
prime to z, P(z), A, B, d_z and the data of W_z, this script checks (pure Python, exact arithmetic):
 (a) z is a double zero of the Hasse polynomial H(x) = sum_{k<p} v_k x^k mod p:  H(z) == (theta H)(z) == 0 and
     (theta^2 H)(z) != 0  (Lemma lem:ssdouble).  So the hypothesis of thm:wronskian(c) holds automatically, and
 (b) the mod-p function f/sqrt(P) == 2(H theta s_p - s_p theta H)/H has a pole at z unless s_p(z) == 0;
     the number of pairs with s_p(z) == 0 is recorded;
 (c) the finite sum T_s = 4 c z sum_{k<p} (A+Bk) s_k z^k satisfies T_s == eta_p T_0 (mod p), where
     T_0 = -pred/p, pred = log_p W_z (rational W_z) or r b_p(W_z) (quadratic W_z), eta_p = chi_{-3 P(z) d_z}(p);
 (d) obs:closed(2) at the same pairs: chi(p) X_p == eps_p T_s (mod p), eps_p = u_{p-1} mod p, from S_p mod p^3.
(c) is the inert-prime form of (G3); (c) and (d) together are the congruence of obs:tatechar(d).
Usage: python3 g3_inert.py [PMAX]   -> data/anomalous/g3_inert.json
"""
import sys, os, json
from fractions import Fraction as Fr
from g3_tate_character import SER, primes, core, kron, md, sgn

HERE = os.path.dirname(os.path.abspath(__file__))
a_, b_, c_ = 10, 3, 9


def predp(W, p):
    if isinstance(W, tuple):
        _, m, (u, v, w), r = W
        P2 = p * p; w0 = md(Fr(u, w), P2); w1 = md(Fr(v, w), P2)
        mul = lambda x, y: ((x[0] * y[0] + m * x[1] * y[1]) % P2, (x[0] * y[1] + x[1] * y[0]) % P2)
        res, base, e = (1, 0), (w0, w1), P2 - 1
        while e:
            if e & 1: res = mul(res, base)
            base = mul(base, base); e >>= 1
        return -md(r, p) * ((res[1] // p) % p) % p
    return -sum(md(e, p) * ((pow(l, p - 1, p * p) - 1) // p) for l, e in W.items()) % p


def seqs(p):
    """v_k and s_k mod p for k < p (recurrence of obs:closed)."""
    v = [1, 2 * b_ % p] + [0] * (p - 2); s = [0, 1] + [0] * (p - 2)
    for n in range(2, p):
        m = n - 1; inv = pow(n ** 3, -1, p)
        c1 = 2 * (2 * n - 1) * (a_ * m * m + a_ * m + b_); c2 = 4 * c_ * m * (4 * m * m - 1)
        v[n] = (c1 * v[n - 1] - c2 * v[n - 2]) * inv % p
        s[n] = (c1 * s[n - 1] - c2 * s[n - 2]) * inv % p
    return v, s


def run(pmax):
    out = {'series': {}, 'summary': {}}
    for z, A, B, dz, W in SER:
        zf = Fr(z); Pz = 1 - 4 * a_ * zf + 16 * c_ * zf * zf; tw = core(-3 * Pz * dz)
        bad = [zf.numerator, zf.denominator, Pz.numerator, Pz.denominator, A, B, dz, 6]
        if isinstance(W, tuple):
            _, m, (u, v, w), r = W; bad += [m, w, u * u - m * v * v, r.numerator, r.denominator]
        else:
            bad += list(W)
        rec = {'pairs': 0, 'double_zero': 0, 'not_double': [], 's_p(z)=0': 0, 'G3_ok': 0, 'G3_bad': [],
               'closed2_ok': 0, 'closed2_bad': [], 'eta=-1': 0}
        for p in primes(7, pmax):
            if any(x % p == 0 for x in bad) or kron(dz, p) != -1: continue
            rec['pairs'] += 1
            v, s = seqs(p); zz = md(zf, p); zk = [pow(zz, k, p) for k in range(p)]
            H = [sum(v[k] * pow(k, j, p) * zk[k] for k in range(p)) % p for j in range(3)]
            if H[0] == 0 and H[1] == 0 and H[2] != 0: rec['double_zero'] += 1
            else: rec['not_double'].append(p)
            rec['s_p(z)=0'] += sum(s[k] * zk[k] for k in range(p)) % p == 0
            Ts = 4 * c_ * zz * sum((A + B * k) * s[k] * zk[k] for k in range(p)) % p
            eta = kron(tw, p); rec['eta=-1'] += eta == -1
            T0 = -predp(W, p) % p
            if (Ts - eta * T0) % p == 0: rec['G3_ok'] += 1
            else: rec['G3_bad'].append(p)
            M = p ** 3; zm = md(zf, M); un = [1, 3]
            for n in range(1, p - 1):
                un.append(((a_ * n * n + a_ * n + 3) * un[n] - c_ * n * n * un[n - 1]) * pow((n + 1) ** 2, -1, M) % M)
            S, bn, zn = 0, 1, 1
            for n in range(p):
                S = (S + (A + B * n) * bn * un[n] * zn) % M
                bn = bn * 2 * (2 * n + 1) * pow(n + 1, -1, M) % M if n + 1 < p else 0; zn = zn * zm % M
            chi = [e for e in (1, -1) if (S - A * e * p) % (p * p) == 0]
            if len(chi) != 1: rec['closed2_bad'].append(p); continue
            X = ((S - A * chi[0] * p) % M // (p * p)) * chi[0] % p
            if (chi[0] * X - sgn(un[p - 1], p) * Ts) % p == 0: rec['closed2_ok'] += 1
            else: rec['closed2_bad'].append(p)
        out['series'][z] = rec
        print(z, {k: (x if not isinstance(x, list) else (x[:8], len(x))) for k, x in rec.items()}, flush=True)
    R = out['series'].values()
    out['summary'] = {k: sum(r[k] for r in R) for k in ('pairs', 'double_zero', 's_p(z)=0', 'G3_ok', 'closed2_ok', 'eta=-1')}
    out['summary'].update({k: sum(len(r[k]) for r in R) for k in ('not_double', 'G3_bad', 'closed2_bad')})
    out['summary']['pmax'] = pmax
    print(out['summary'])
    return out


if __name__ == '__main__':
    pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    R = run(pmax)
    json.dump(R, open(os.path.join(HERE, '..', 'data', 'anomalous', 'g3_inert.json'), 'w'), indent=1)
