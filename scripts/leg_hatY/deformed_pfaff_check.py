"""Check the deformed Pfaff form of the companion (exact rationals at several rational w)."""
from fractions import Fraction as Fr
FAM = {'Leg32': (Fr(1, 2), 16, (32, 12, 256)), 'Leg54': (Fr(1, 3), 27, (54, 21, 729))}
def poch(x, n):
    r = Fr(1)
    for i in range(n): r *= x + i
    return r
def rho(abc, w, N):
    A0, b, c = abc
    P = lambda n: 2*(2*n-1)*(A0*n*n-A0*n+b); Q = lambda n: 4*c*(n-1)*(2*n-1)*(2*n-3)
    r = [Fr(0), Fr(1)]
    for k in range(2, N+1):
        n = k + w
        r.append((P(n)*r[-1]-Q(n)*r[-2])/n**3)
    return r
def sighat_pfaff(a, R, w, N):
    mu0 = [poch(a, i)/poch(1, i) for i in range(N+1)]
    nu = [poch(1-a, i)/poch(1, i) for i in range(N+1)]
    M = [(poch(a+w, j)/poch(1+w, j))**2 for j in range(N+1)]
    psi = [Fr(0)]
    for j in range(1, N+1):
        psi.append(M[j]*sum(mu0[i-1]/((i+w)**2*M[i]) for i in range(1, j+1)))
    out = []
    for k in range(N+1):
        C = poch(Fr(1,2)+w, k)/poch(1+w, k)
        out.append(Fr(1,2)*4**k*R**(k-1)*C*sum(nu[k-j]*psi[j] for j in range(k+1)))
    return out
def _main():
  for fam, (a, R, abc) in FAM.items():
      for w in [Fr(1,7), Fr(-2,9), Fr(3,5), Fr(5,11)]:
          N = 25
          r = rho(abc, w, N)
          sh = [(1+2*w)/(1+w)**3*x for x in r]
          pf = sighat_pfaff(a, R, w, N)
          print(fam, w, all(sh[k] == pf[k] for k in range(N+1)))
if __name__ == '__main__': _main()
