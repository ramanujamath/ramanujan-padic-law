"""Pieces of hat Y mod p from the deformed Pfaff form."""
from yhat_modp import D, md, SER
from math import comb
from fractions import Fraction as Fr

def pieces(ser, p):
    fam, a, R, abc, z, A, B = ser
    D.p = p
    am = md(a, p); m = (-am) % p; mp = p-1-m; h = (p-1)//2
    w = D(0, 1)
    t = md(4*R*z, p)
    mu = [0]*p; v = 1
    for n in range(p):
        mu[n] = v if n <= m else 0
        v = v*(am+n) % p*pow(n+1, -1, p) % p if n+1 < p else 0
    nu = [((-1)**n*comb(mp, n)) % p if n <= mp else 0 for n in range(p)]
    psi = [D(0)]
    for j in range(1, p):
        f = (D(j-1-m)+w)/(D(j)+w)
        psi.append(f*f*psi[-1] + D(mu[j-1])/((D(j)+w)*(D(j)+w)))
    half = md(Fr(1, 2), p)
    P = dict(B=0, C1=0, C2=0, N1=0, N2=0)
    Cs = [D(1)]
    for l in range(p-1):
        if l < h: Cs.append(Cs[-1]*(D(half+l)+w)/(D(1+l)+w))
        elif l == h: Rr = Cs[h].a*pow(1+h, -1, p) % p; Cs.append(D(0, Rr))
        else: Rr = Rr*(half+l) % p*pow(1+l, -1, p) % p; Cs.append(D(0, Rr))
    for k in range(1, p):
        C = Cs[k]
        N1 = D(0); N2 = D(0)
        for j in range(1, k+1):
            if j <= m: N1 = N1 + D(nu[k-j])*psi[j]
            else: N2 = N2 + D(nu[k-j])*psi[j]
        N = N1 + N2
        tk = pow(t, k, p); W = (A+B*k) % p
        P['B'] += B*tk*C.a*N.a
        if k <= h: P['C1'] += W*tk*C.b*N.a
        else: P['C2'] += W*tk*C.b*N.a
        P['N1'] += W*tk*C.a*N1.b
        P['N2'] += W*tk*C.a*N2.b
    f = md(Fr(1, 2*R), p)
    return {k: v*f % p for k, v in P.items()}

if __name__ == '__main__':
    from yhat_modp import yhat_direct
    for ser in SER:
        for p in [31, 37, 41, 43, 47, 53]:
            pc = pieces(ser, p)
            print(ser[0], ser[4], p, sum(pc.values()) % p == yhat_direct(ser, p)[1])
