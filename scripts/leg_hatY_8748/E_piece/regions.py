# Split G0 = sum_{j<=k<=h} a_k f_j by N = floor(p/3): I (k<=N), II (j<=N<k), III (N<j).
import sys
from common import *
from fit import fit, show
def regions(p):
    h = (p-1)//2; N = p//3; a, f = terms(p); z = P.of(p, K, 0)
    I = II = III = z; F1 = z; F2 = z
    for k in range(1, h+1):
        if k <= N: F1 = F1+f[k]; I = I+a[k]*F1
        else: F2 = F2+f[k]; II = II+a[k]*F1; III = III+a[k]*F2
    return I, II, III
def qq(a, p):  # Fermat quotient mod p^2 (lift)
    P3 = p**3; return ((pow(a, p-1, P3)-1)//p) % (p*p)
if __name__ == '__main__':
    pr = list(primerange(13, int(sys.argv[1]) if len(sys.argv) > 1 else 200))
    rows1 = {}
    data = {}
    for p in pr:
        I, II, III = regions(p); e = kr(5, p)
        data[p] = (I, II, III)
        names = ['1', 'q2', 'q3', 'q5']
        b = basis(p, names)
        rows1[p] = [[x.mod(1)*e % p]+b for x in (I, II*(1/P.of(p, K, p)), III, I+II+III)]
    for i, nm in enumerate(['I', 'II/p', 'III', 'G0']):
        rows = {p: rows1[p][i] for p in pr}
        print(nm, 'first digit (times (5/p)):', show(fit(rows, pr, ['y', '1', 'q2', 'q3', 'q5']), ['y', '1', 'q2', 'q3', 'q5']))
