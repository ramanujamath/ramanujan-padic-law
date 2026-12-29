# (N) at 1/576: shifted-kernel double sums.
# D_{w,s} = sum_{M<=h} c_M sum_{j<M} 2^j C(2M-1+s, j) C(h,j) w_j  (mod p),  c_M = 2(-1)^M/(M C(h,M)),
# so A'' = D_{H,0}.  Lattice search (law basis of leg576_tau_fit plus q_p(2), q_p(3), 1) over 13 <= p < 330
# for laws of single D_{w,s} and relations among them, K_p and the basis; direct check of the two new laws at 331 <= p < 700.
import sys, math
from math import comb
sys.path.insert(0, '.')
import flint
import leg576_tau_fit as m
from leg576_tau_fit import basis, primerange, Li2

def q(a, p): return ((pow(a, p-1, p*p)-1)//p) % p

def dsums(p, weights=None, shifts=(-1, 0, 1)):
    h = (p-1)//2; inv = lambda a: pow(a % p, -1, p)
    H = [0]*p; H2 = [0]*p; O = [0]*(h+1)
    for t in range(1, p): H[t] = (H[t-1]+inv(t)) % p; H2[t] = (H2[t-1]+inv(t*t)) % p
    for t in range(1, h+1): O[t] = (O[t-1]+inv(2*t-1)) % p
    W = {'1': [1]*(h+1), 'H': H[:h+1], 'H2': H2[:h+1], 'HH': [x*x % p for x in H[:h+1]],
         '1/j': [0]+[inv(j) for j in range(1, h+1)], 'H/j': [0]+[H[j]*inv(j) % p for j in range(1, h+1)],
         'O': O, 'H_2j': [H[2*j] for j in range(h+1)], '1/(2j+1)': [inv(2*j+1) for j in range(h)]+[0],
         '1/(j+1)': [inv(j+1) for j in range(h+1)]}
    if weights: W = {k: W[k] for k in weights}
    Ch = [comb(h, j) % p for j in range(h+1)]
    c = [0]+[2*(-1)**M*inv(M*Ch[M]) % p for M in range(1, h+1)]
    out = {}
    for s in shifts:
        for wn, w in W.items():
            tot = 0
            for M in range(1, h+1):
                n = 2*M-1+s; acc = 0; b = 1
                for j in range(M):
                    acc += b*pow(2, j, p)*Ch[j]*w[j]
                    b = b*(n-j)//(j+1) if j < n else 0
                tot += c[M]*(acc % p)
            out[f'{wn}|s{s}'] = tot % p
    K = sum(Ch[k]**2*H[k]*inv(k) for k in range(1, h+1)) % p
    return out, K

def relations(cols, names, prs, bound=10**4):
    N = math.prod(prs); vecs = []
    for col in cols:
        x = 0
        for p, v in zip(prs, col): Np = N//p; x = (x+int(v)*Np*pow(Np, -1, p)) % N
        vecs.append(x)
    n = len(vecs); rows = [[int(i == k) for k in range(n)]+[v] for i, v in enumerate(vecs)]
    rows.append([0]*n+[N])
    B = flint.fmpz_mat(rows).lll(); out = []
    for r in range(B.nrows()):
        row = [int(B[r, c]) for c in range(n+1)]
        if row[-1] == 0 and any(row[:n]) and max(abs(x) for x in row[:n]) < bound:
            out.append({names[i]: row[i] for i in range(n) if row[i]})
    return out

if __name__ == '__main__':
    prs = list(primerange(13, 330))
    DS = [dsums(p) for p in prs]; BS = [basis(p) for p in prs]; keys = list(DS[0][0])
    red = ['q2^2', 'q3^2', 'q2q3', 'Li(-2)', 'Li(1/3)', 'Li(1/9)', 'Li(2/3)', 'chi4L4']
    rb = [[q(2, p) for p in prs], [q(3, p) for p in prs], [1]*len(prs)] + \
         [[b[m.NAMES.index(x)] for b in BS] for x in red]
    names = ['T', 'q2', 'q3', '1']+red
    print(f'laws of single D_(w,s), {len(prs)} primes 13<=p<330 (row: coefficients of a relation that sums to 0 mod p):')
    for k in keys:
        r = [x for x in relations([[d[0][k] for d in DS]]+rb, names, prs) if 'T' in x]
        print(' ', k, r[0] if r else 'none')
    A0 = [d[0]['H|s0'] for d in DS]; A1 = [d[0]['H|s1'] for d in DS]; K = [d[1] for d in DS]
    for nm, v in [("K", K), ("A''-K", [(a-k) % p for a, k, p in zip(A0, K, prs)]),
                  ("A''+A''_1-K", [(a+b-k) % p for a, b, k, p in zip(A0, A1, K, prs)])]:
        r = [x for x in relations([v]+rb, names, prs) if 'T' in x]
        print(' ', nm, r[0] if r else 'none')
    ok1 = ok2 = 0; P2 = list(primerange(331, 700))
    for p in P2:
        d, Kp = dsums(p, weights=['H'], shifts=(0, 1)); inv = lambda a: pow(a % p, -1, p)
        a0, a1 = d['H|s0'], d['H|s1']; q2, q3 = q(2, p), q(3, p)
        ok1 += a1 == (4*q2*q2-2*q3*q3-2*Li2(p-2, p)-2*Li2(inv(3), p)+Li2(inv(9), p)) % p
        ok2 += (a0+a1-Kp) % p == (6*q2*q2-4*Li2(p-2, p)) % p
    print(f"direct check 331<=p<700 ({len(P2)} primes): A''_1 law {ok1}/{len(P2)}, A''+A''_1-K law {ok2}/{len(P2)}")
