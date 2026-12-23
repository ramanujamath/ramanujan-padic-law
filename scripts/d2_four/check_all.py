"""T_1 law, hat Y laws and the p^4 formula for the eleven rational-W series of (10,3,9) and L9.

thm (sec/digits.tex, "d_2 for (10,3,9), 6A, L5, L9"): with u~_{p-1} == chi c^{p-1} (mod p^2),
  S_p == chi p A + chi p^2 X^lam + p^3 [ (c_z - c z (4c_z/b + B)) L + chi ( q_p(c z) X_p + 4 c z hat Y ) ]  (mod p^4),
and Conjecture B <=> hat Y == Q_z + ((4c_z/b + B)/4) chi L (mod p).  Also checks (N1), (N2) and u~_{p-1}.
Usage: python3 check_all.py [PMAX]
"""
import sys
from common import *
from series import SER, data, admissible, t1_law

L2 = lambda t: ('Li', Fr(t))
QZ = [
    {('q', 2, 3): Fr(4, 3), ('q', 3, 3): Fr(2, 3), L2(-2): Fr(1, 9), L2(-3): Fr(4, 9), L2(-4): Fr(8, 9), L2(-5): Fr(16, 9),
     L2(Fr(-5, 3)): Fr(-5, 3), L2(Fr(-5, 4)): Fr(8, 9), L2(-9): Fr(-2, 9), L2(Fr(1, 9)): Fr(-4, 3), L2(-15): Fr(-1, 9), L2(Fr(-25, 2)): Fr(-2, 9)},
    {L2(-2): Fr(-18), ('q', 3, 3): Fr(9), ('q', 2, 3): Fr(-36)},
    {('q', 2, 2): Fr(620), ('q', 2, 3): Fr(-264), ('q', 2, 11): Fr(748), ('q', 3, 3): Fr(-384), ('q', 3, 11): Fr(33), ('q', 11, 11): Fr(-121),
     L2(-2): Fr(1259), L2(-3): Fr(-91), L2(Fr(1, 9)): Fr(444), L2(Fr(-9, 2)): Fr(-114), L2(-11): Fr(17), L2(Fr(3, 11)): Fr(297),
     L2(Fr(1, 33)): Fr(495), L2(-242): Fr(2)},
    {('q', 2, 3): Fr(6), ('q', 3, 3): Fr(-3), L2(-2): Fr(6)},
    {('q', 2, 2): Fr(-34), ('q', 2, 3): Fr(-6), ('q', 2, 5): Fr(-40), ('q', 3, 3): Fr(-18), ('q', 3, 5): Fr(-15), L2(-2): Fr(-21), L2(-3): Fr(-9),
     L2(-4): Fr(48), L2(Fr(-3, 2)): Fr(-32), L2(-5): Fr(-32), L2(Fr(-5, 3)): Fr(30), L2(Fr(-5, 4)): Fr(100), L2(-9): Fr(15), L2(Fr(1, 9)): Fr(21),
     L2(-15): Fr(-1), L2(Fr(1, 25)): Fr(25), L2(Fr(-25, 2)): Fr(-10)},
    {('q', 2, 2): Fr(-568), ('q', 2, 3): Fr(-546), ('q', 2, 5): Fr(-310), ('q', 3, 3): Fr(-267), ('q', 3, 5): Fr(-195), ('q', 5, 5): Fr(-25),
     L2(-2): Fr(744), L2(-3): Fr(487), L2(-4): Fr(-1196), L2(Fr(-3, 2)): Fr(44), L2(-5): Fr(529), L2(Fr(-5, 3)): Fr(-900), L2(Fr(-5, 4)): Fr(-1376),
     L2(-9): Fr(-489), L2(Fr(1, 9)): Fr(-60), L2(-15): Fr(255), L2(Fr(1, 25)): Fr(-50), L2(Fr(-25, 2)): Fr(176), L2(Fr(9, 25)): Fr(350)},
    {('q', 2, 3): Fr(-2), ('q', 3, 3): Fr(1, 2), L2(-2): Fr(-2, 3), L2(-3): Fr(-1, 3)},
    {('q', 2, 3): Fr(-3, 2), ('q', 3, 3): Fr(3, 8), L2(-2): Fr(-3, 4)},
    {('q', 2, 2): Fr(-4000), ('q', 2, 3): Fr(-2220), ('q', 2, 7): Fr(-4606), ('q', 2, 11): Fr(-3146), ('q', 3, 3): Fr(-822), ('q', 3, 7): Fr(-1659),
     ('q', 3, 11): Fr(-726), ('q', 7, 7): Fr(-2156), ('q', 7, 11): Fr(-5390), ('q', 11, 11): Fr(1089), L2(-2): Fr(1458), L2(-3): Fr(1877),
     L2(-6): Fr(4055), L2(Fr(-4, 3)): Fr(7206), L2(-7): Fr(-1988), L2(Fr(-7, 2)): Fr(11054), L2(Fr(1, 9)): Fr(-426), L2(Fr(-9, 2)): Fr(3198),
     L2(Fr(-7, 4)): Fr(5880), L2(-11): Fr(-1079), L2(Fr(-11, 3)): Fr(23094), L2(Fr(3, 11)): Fr(-198), L2(Fr(-9, 7)): Fr(7644),
     L2(Fr(-11, 7)): Fr(-11095), L2(-21): Fr(-6523), L2(Fr(1, 28)): Fr(3332), L2(Fr(-21, 11)): Fr(10021), L2(Fr(1, 33)): Fr(-561),
     L2(Fr(1, 49)): Fr(-539), L2(-63): Fr(49), L2(Fr(22, 49)): Fr(-14700), L2(Fr(-77, 4)): Fr(-1096), L2(Fr(33, 49)): Fr(-8036),
     L2(-98): Fr(-599), L2(Fr(-121, 7)): Fr(259), L2(Fr(9, 121)): Fr(-9680), L2(Fr(49, 121)): Fr(-6050), L2(-242): Fr(72)},
    {('q', 2, 2): Fr(-1, 4)},
    {('q', 3, 3): Fr(-9, 2)},
]


def qz(Q, p):
    v = 0
    for k, cf in Q.items():
        f = Li2(k[1], p) if k[0] == 'Li' else fq(k[1], p, p) * fq(k[2], p, p)
        v += md(cf, p) * f
    return v % p


def main(PMAX):
    lines = []
    for ser, Q in zip(SER, QZ):
        fam, z, A, B, cz, W = ser
        a, b, c = FAM[fam]
        S = sorted({l for l in [2, 3] + list(W) + [q for q in primes(2, 60) if (z.denominator * z.numerator) % q == 0]})
        cnt = dict(n=0, t1=0, yh=0, p4=0, up=0, split=0, p4s=0)
        for p in primes(11, PMAX):
            if not admissible(ser, p) or any(l % p == 0 for l in S): continue
            D = data(ser, p)
            chi, L = D['chi'], D['L']
            cnt['n'] += 1
            cnt['t1'] += t1_law(ser, p, D)
            cnt['yh'] += D['Yh'] == (qz(Q, p) + md((4 * cz / b + B) / 4, p) * chi * L) % p
            # u~_{p-1} == chi c^{p-1} mod p^2 (u~ = v/binom(2n,n))
            ut = D['v'][p - 1] * pow(comb(2 * p - 2, p - 1) // p, -1, p * p) % (p * p)   # v/binom; binom = p*unit
            # v_{p-1} = binom(2p-2,p-1) u~ with binom == -p(1+2p): compare v_{p-1}/p
            cnt['up'] += (D['v'][p - 1] - comb(2 * p - 2, p - 1) * chi * pow(c, p - 1, p ** 3)) % p ** 3 == 0
            Lc = md(cz - c * z * (4 * cz / b + B), p)
            pred = (chi * p * A + chi * p * p * D['Xl'] + p ** 3 * ((Lc * L + chi * (fq(c * z, p, p) * (D['Xt'] % p) + md(4 * c * z, p) * D['Yh'])) % p)) % p ** 4
            ok = D['Sp'] == pred
            cnt['p4'] += ok
            if chi == 1: cnt['split'] += 1; cnt['p4s'] += ok
        lines.append(f"{fam} at {z} (A+Bn = {A}+{B}n, c_z = {cz}): primes 11<=p<{PMAX} admissible: {cnt['n']} "
                     f"(split {cnt['split']}); T1 law {cnt['t1']}; hat Y law {cnt['yh']}; u~_(p-1) == chi c^(p-1) {cnt['up']}; "
                     f"p^4 formula from S_p {cnt['p4']}")
    return lines


if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    print('\n'.join(main(PMAX)))
