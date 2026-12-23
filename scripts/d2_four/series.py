"""The eleven rational-W series of (10,3,9) and L9: data, T_1 law, hat Y."""
from common import *

# name, family, z, A, B, c_z, W exponents (X_p = sum c_l q_p(l))
SER = [
    ('1039', Fr(1, 100), 3, 16, Fr(-9), {2: 2, 5: -1}),
    ('1039', Fr(1, 324), 13, 80, Fr(-21), {2: -2, 3: 1}),
    ('1039', Fr(1, 39204), 899, 9520, Fr(-69), {2: 2, 3: Fr(-5, 2), 11: Fr(1, 2)}),
    ('1039', Fr(-1, 108), 13, 56, Fr(24), {2: -2, 3: 2}),
    ('1039', Fr(-1, 2700), 253, 1976, Fr(114), {2: -2, 3: -4, 5: 4}),
    ('1039', Fr(-1, 24300), 2239, 22568, Fr(240), {2: 10, 3: 6, 5: -8}),
    ('1039', Fr(-1, 12), 3, 8, Fr(6), {2: 2}),
    ('1039', Fr(1, 54), 1, 5, Fr(-33, 8), {2: -1, 3: Fr(1, 2)}),
    ('L9', Fr(1, 640332), 58831, 786638, Fr(-561), {2: -2, 7: -20, 11: 16}),
    ('L9', Fr(-1, 54), 2, 7, Fr(33, 8), {2: 1}),
    ('L9', Fr(-1, 243), 26, 133, Fr(39), {3: 2}),
]


def data(ser, p, K=6):
    fam, z, A, B, cz, W = ser
    a, b, c = FAM[fam]
    M = p ** K
    P = lambda n: 2 * (2 * n - 1) * (a * n * n - a * n + b)
    Q = lambda n: 4 * c * (n - 1) * (2 * n - 1) * (2 * n - 3)
    v, s = seqs(FAM[fam], p, M)
    zz = md(z, M)
    T1 = sum((A + B * k) * s[k] * pow(zz, k, M) for k in range(p)) % M
    Sp = sum((A + B * k) * v[k] * pow(zz, k, M) for k in range(p)) % p ** 4
    sg = [1, 0]
    for k in range(1, p):
        n = k + p
        sg.append((P(n) * sg[-1] - Q(n) * sg[-2]) * pow(n ** 3, -1, M) % M)
    Ss = sum((A + B * (p + n)) * sg[n + 1] * pow(zz, n, M) for n in range(p)) % M
    num = (-comb(2 * p - 2, p - 1) * Ss) % M
    assert num % (p * p) == 0
    TY = (num // (p * p)) * pow(4 * c, -1, p ** 3) % p ** 2
    d = (TY - T1) % p ** 2
    assert d % p == 0
    Yh = (d // p) % p
    L, chi = Lm3(p)
    Xt = sum(md(e, p * p) * fq(l, p, p * p) for l, e in W.items()) % (p * p)
    Xl = (Xt - p * sum(md(e, p) * fq(l, p, p) ** 2 * pow(2, -1, p) for l, e in W.items())) % (p * p)
    return dict(T1=T1 % p ** 2, Sp=Sp, Yh=Yh, L=L, chi=chi, Xt=Xt, Xl=Xl, a=a, b=b, c=c, v=v)


def admissible(ser, p):
    fam, z, A, B, cz, W = ser
    a, b, c = FAM[fam]
    bad = [z.numerator, z.denominator, A, B, cz.numerator, cz.denominator, c, a * a - 4 * c, 6]
    bad += [(1 - 4 * a * z + 16 * c * z * z).numerator]
    return all(x % p for x in bad if x)


def t1_law(ser, p, D):
    fam, z, A, B, cz, W = ser
    a, b, c = FAM[fam]
    kap = md(cz / (2 * b) + Fr(A, 4), p)
    pred = (D['Xl'] * md(1 / (4 * c * z), p * p) + p * D['chi'] * kap * D['L']) % p ** 2
    return D['T1'] == pred


if __name__ == '__main__':
    import sys
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    for ser in SER:
        ok = n = 0; sp = 0
        for p in primes(11, PMAX):
            if not admissible(ser, p): continue
            D = data(ser, p)
            r = t1_law(ser, p, D); ok += r; n += 1
        print(ser[0], ser[1], 'T1 law', ok, '/', n)
