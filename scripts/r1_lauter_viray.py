"""Route R1/2: Lauter-Viray local multiplicities for the CM pair (d1,d2) = (-3, -12p^2) (z = 1/54 family (10,3,9)).

Lauter-Viray (arXiv:1206.6942, Cor. 1.6), d1 = -3 squarefree, ell > 2:
  v_ell(J(d1,d2)^{8/(w1 w2)}) = sum_{x^2 < d1 d2, x even} T_ell(m_x),  m_x = (d1 d2 - x^2)/4 = 9p^2 - y^2 (x = 2y),
  T_ell(m) = (1/e) rho(m) sum_{r>=1} A(m/ell^r)            if ell does not divide f2 = 2p,
           = rho(m) A(m/ell^{1+v_ell(f2)})                  if ell | f2,
  rho(m) = 0 if (-3,-m)_3 = -1 (ell != 3), else 2^{[3|m]};  A(N) = # invertible ideals of Z[rho] of norm N with the
  conductor conditions of LV Thm 1.5.  Validated (2026-12-14): equals (2/3) v_ell(H_{-12p^2}(0)) for every odd ell,
  p = 7, 13 (J(-3,d2) = +-H_{d2}(0)).
Finding: the level-6 Atkin-Lehner-signed numbers (weight 2: prod x(zeta); weight 4: R_p) are NOT periodic-weight
combinations sum_y w(y mod m) T_ell(m_y) (weight 2) or sum_y y w'(y mod m) T_ell(m_y) (weight 4) for m = 6,12,24,36;
level 6 removes primes (17,23,29,41 at p=7) that level 1 has.  The level-6 count needs Eichler orders of level 6 in
B_{ell,inf} (embedding data at 2 and 3), not a congruence filter on x.
"""
import cypari2
from fractions import Fraction as Fr
pari = cypari2.Pari(); pari.allocatemem(10**9)
def fac(n):
    if n == 1: return {}
    f = pari(f'factor({n})'); return {int(f[0][i]): int(f[1][i]) for i in range(len(f[0]))}
def ideals_count(N, f2, ell):
    if N < 1: return 0
    tot = 1
    for q, k in fac(N).items():
        if q == 3: c = 1
        elif q % 3 == 1:
            c = k + 1
            if f2 % q == 0 and q != ell: c = 2
        else:
            if k % 2: return 0
            c = 1
            if f2 % q == 0 and q != ell and k >= 2: return 0
        tot *= c
    return tot
def LV_term(m, ell, p):
    f2 = 2 * p
    if m <= 0: return 0
    if ell != 3 and int(pari(f'hilbert(-3,{-m},3)')) == -1: return 0
    rho = 2 if m % 3 == 0 else 1; e = 2 if ell == 3 else 1
    if f2 % ell:
        s = 0; r = 1
        while m % (ell**r) == 0: s += ideals_count(m // ell**r, f2, ell); r += 1
        return Fr(rho * s, e)
    v = 2 if ell == p else 1
    return rho * ideals_count(m // ell**v, f2, ell) if m % (ell**v) == 0 else 0
if __name__ == '__main__':
    for p in (7, 13):
        H0 = pari(f'polcoef(polclass({-12*p*p}),0)')
        for ell in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]:
            lv = sum(LV_term(9*p*p - y*y, ell, p) for y in range(-3*p + 1, 3*p))
            act = Fr(2, 3) * int(pari(f'valuation({H0},{ell})'))
            if lv or act: print(p, ell, lv, act, 'OK' if lv == act else 'MISMATCH')
