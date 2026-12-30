"""Ramanujan sums S = sum (A+Bn) binom(2n,n) u_n z^n (convergent cases; (10,3,9) at -1/12 diverges) vs the twins I_u, I_s."""
import mpmath as mp
mp.mp.dps = 30
def useq(abc, N):
    a, b, c = abc
    u = [mp.mpf(1), mp.mpf(b)]
    for n in range(2, N):
        u.append(((a*n*n - a*n + b)*u[n-1] - c*(n-1)**2*u[n-2])/(n*n))
    return u
for name, abc, z, A, B, Iu, Is in [('L9 -1/54', (9,3,27), mp.mpf(-1)/54, 2, 7, mp.mpf(5)/4, -mp.mpf(3)/8), ('L9 -1/243', (9,3,27), mp.mpf(-1)/243, 26, 133, 8, -mp.mpf(9)/2),
        ('1039 -1/108', (10,3,9), mp.mpf(-1)/108, 13, 56, 4, -3),
        ('1039 -1/2700', (10,3,9), mp.mpf(-1)/2700, 253, 1976, 10, -mp.mpf(33)/2), ('1039 -1/24300', (10,3,9), mp.mpf(-1)/24300, 2239, 22568, 16, -36)]:
    u = useq(abc, 1500)
    S = mp.fsum((A+B*n)*mp.binomial(2*n, n)*u[n]*z**n for n in range(1500))
    v = (S*mp.pi)**2
    c = abc[2]
    print(name, 'S*pi =', mp.nstr(S*mp.pi, 20), '(S pi)^2 =', mp.identify(v), ' I_u^2/(S pi)^2 =', mp.identify(Iu**2/v), ' Is/Iu=', Is/Iu)
