"""Check the deformed L9 companion in binomial form, exactly at several rational w."""
from fractions import Fraction as Fr

def poch(x, n):
    r = Fr(1)
    for i in range(n): r *= x + i
    return r

def fact(n):
    r = 1
    for i in range(2, n+1): r *= i
    return r

def sig_rec(w, N):
    a, b, c = 9, 3, 27
    rho = [Fr(0), Fr(1)]
    for k in range(2, N):
        n = k + w
        rho.append((2*(2*n-1)*(a*n*(n-1)+b)*rho[-1] - 4*c*(n-1)*(2*n-1)*(2*n-3)*rho[-2]) / n**3)
    return [(1+2*w)/(1+w)**3 * r for r in rho]

def sig_closed(w, N):
    kap = {}
    for j in range(1, N):
        rhs = Fr(-3)**(j-1) * poch(1+w, j-1) / fact(j-1)
        prev = kap.get(j-3, Fr(0))
        kap[j] = (rhs - 27*(j+w-1)*(j+w-2)*prev) / (j+w)**2
    out = [Fr(0)]
    for k in range(1, N):
        s = sum(Fr(3)**(k-j) * poch(1+j+w, k-j) / fact(k-j) * kap[j] for j in range(1, k+1))
        out.append(Fr(1, 2) * 4**k * poch(Fr(1, 2)+w, k) / poch(1+w, k) * s)
    return out

if __name__ == '__main__':
  for w in [Fr(0), Fr(1, 7), Fr(-2, 5), Fr(3, 11)]:
    A = sig_rec(w, 25); B = sig_closed(w, 25)
    print(w, all(x == y for x, y in zip(A, B)))
