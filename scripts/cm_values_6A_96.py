"""CM values of Apery's Hauptmodul w = (eta(t)eta(6t)/(eta(2t)eta(3t)))^12 for 6A at z=1/96 (tau0 = i/sqrt2).
Prints: the disc -8 values for the Gamma0(6)-Heegner structure (w=1) and for tau0's structure (w0, 1/w0),
and the degree-20 integer polynomial of the conductor-11 values with tau0's structure (contains w(11 tau0))."""
import mpmath as mp, math
mp.mp.dps = 400
def eta(t):
    q = mp.e ** (2j * mp.pi * t); return mp.e ** (2j * mp.pi * t / 24) * mp.qp(q)
def wA(t): return (eta(t) * eta(6 * t) / (eta(2 * t) * eta(3 * t))) ** 12
def values(Delta, Amax, cond, betas=None):
    vals = []
    for A in range(1, Amax):
        if not cond(A): continue
        for B in range(-A + 1, A + 1):
            if betas and all((B - b) % 12 for b in betas): continue
            if (B * B - Delta) % (4 * A): continue
            C = (B * B - Delta) // (4 * A)
            if math.gcd(math.gcd(A, B), C) != 1: continue
            v = wA((-B + mp.sqrt(Delta)) / (2 * A))
            if all(abs(v - u) > mp.mpf(10) ** -40 * max(1, abs(u)) for u in vals): vals.append(v)
    return vals
if __name__ == '__main__':
    print('Heegner (6|A) disc -8:', [mp.nstr(v, 15) for v in values(-8, 200, lambda A: A % 6 == 0, (4, -4))])
    st = lambda A: A % 2 == 0 and A % 3 != 0
    print('tau0 structure disc -8:', [mp.nstr(v, 15) for v in values(-8, 200, st)])
    vals = values(-968, 1500, st)
    vals += [1 / v for v in vals if not any(abs(1 / v - u) < mp.mpf(10) ** -30 * max(1, abs(u)) for u in vals)]
    co = [mp.mpc(1)]
    for v in vals:
        new = [mp.mpc(0)] * (len(co) + 1)
        for i, c in enumerate(co): new[i] += c; new[i + 1] -= c * v
        co = new
    print('degree', len(vals), 'max deviation from integers', mp.nstr(max(abs(c.real - mp.nint(c.real)) for c in co), 5))
    print('coefficients:', [int(mp.nint(c.real)) for c in co])
