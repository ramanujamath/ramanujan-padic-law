"""Archimedean deformed companion: f(w) = sum_n (A+B(n+w)) (sigma_n(w) - kappa(w) r_n(w)) z^n,
kappa(w) = lim sigma_n(w)/r_n(w).  Computes f(0), f'(0) (central differences) for the five L8 series."""
import mpmath as mp
mp.mp.dps = 60
from fractions import Fraction as Fr
SER = {'1/64': (1, 6, Fr(1, 64)), '1/1600': (61, 462, Fr(1, 1600)), '-1/128': (7, 30, Fr(-1, 128)),
       '-1/768': (11, 70, Fr(-1, 768)), '-1/156800': (2081, 24882, Fr(-1, 156800))}
def P(n): return 2*(2*n-1)*(12*n*n-12*n+4)
def Q(n): return 128*(n-1)*(2*n-3)*(2*n-1)
N = 420
def seqs(w):
    r = [mp.mpf(1)]; rm = mp.mpf(0)
    s = [mp.mpf(0), (1-4*w*w)/(1+w)**3]
    r.append(P(1+w)*r[0]/(1+w)**3)
    for k in range(2, N):
        n = k+w
        r.append((P(n)*r[-1]-Q(n)*r[-2])/n**3)
        s.append((P(n)*s[-1]-Q(n)*s[-2])/n**3)
    return r, s
def f(w, A, B, z):
    r, s = seqs(w); kap = s[-1]/r[-1]
    return sum((A+B*(n+w))*(s[n]-kap*r[n])*mp.mpf(z.numerator)/z.denominator**1*0+0 for n in range(0)) or \
        sum((A+B*(n+w))*(s[n]-kap*r[n])*(mp.mpf(z.numerator)/z.denominator)**n for n in range(N)), kap
if __name__ == '__main__':
    h = mp.mpf(10)**-18
    for name, (A, B, z) in SER.items():
        f0, k0 = f(mp.mpf(0), A, B, z)
        fp, kp = f(h, A, B, z); fm, km = f(-h, A, B, z)
        d = (fp-fm)/(2*h); dk = (kp-km)/(2*h)
        print(name, 'f0=', mp.nstr(f0, 40), " f'(0)=", mp.nstr(d, 40), ' kappa0=', mp.nstr(k0, 30), " kappa'=", mp.nstr(dk, 30))
