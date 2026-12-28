"""Exact check of the reflection lemma at w=-N for several C-families:
  hat sigma_k(-N) = c^{k+1-N} beta_k(-N) (u_{N-1-k} st_{N-1} - st_{N-1-k} u_{N-1}),
  r_k(-N)        = 2N^2 c^{k+1-N} beta_k(-N) (u_{N-1-k} st_N - st_{N-1-k} u_N),
beta_k(w) = 4^k (1/2+w)_k/(1+w)_k; r, rho solve the C-family recurrence at index k+w."""
from fractions import Fraction as Fr

def poch(x, n):
    r = Fr(1)
    for i in range(n): r *= x + i
    return r

FAM = {'6A': (7, 2, -8), '1039': (10, 3, 9), 'L5': (11, 3, -1), 'L9': (9, 3, 27), 'x1': (8, 4, 32),
       '17672': (17, 6, 72), 'x2': (8, 4, 16), 'x3': (12, 4, 16), 'x4': (5, 2, -3)}

def crec(abc, w, N, init):
    a, b, c = abc
    y = list(init)
    for k in range(len(init), N):
        n = k + w
        y.append((2*(2*n-1)*(a*n*(n-1)+b)*y[-1] - 4*c*(n-1)*(2*n-1)*(2*n-3)*y[-2]) / n**3)
    return y

def zag(abc, N):
    a, b, c = abc
    u = [Fr(1), Fr(b)]; t = [Fr(0), Fr(1, 2)]
    for n in range(2, N + 1):
        for y in (u, t):
            y.append(((a*n*n - a*n + b)*y[n-1] - c*(n-1)**2*y[n-2]) / (n*n))
    return u, t

if __name__ == '__main__':
    for nm, abc in FAM.items():
        a, b, c = abc
        ok = True
        for N in range(2, 13):
            w = Fr(-N)
            rho = crec(abc, w, N, [Fr(0), Fr(1)])[:N]          # rho_0=0, rho_1=1
            # first solution: r_{-1}=0, r_0=1
            yy = [Fr(0), Fr(1)]
            for k in range(1, N):
                n = k + w
                yy.append((2*(2*n-1)*(a*n*(n-1)+b)*yy[-1] - 4*c*(n-1)*(2*n-1)*(2*n-3)*yy[-2]) / n**3)
            r = yy[1:]
            u, t = zag(abc, N)
            for k in range(N):
                beta = Fr(4)**k * poch(Fr(1, 2)+w, k) / poch(1+w, k)
                sh = (1+2*w)/(1+w)**3 * rho[k]
                ok &= sh == Fr(c)**(k+1-N) * beta * (u[N-1-k]*t[N-1] - t[N-1-k]*u[N-1])
                ok &= r[k] == 2*N*N*Fr(c)**(k+1-N) * beta * (u[N-1-k]*t[N] - t[N-1-k]*u[N])
        print(nm, ok)
