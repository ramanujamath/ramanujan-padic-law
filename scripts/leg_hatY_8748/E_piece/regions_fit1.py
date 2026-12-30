from regions import *
pr = list(primerange(13, 260))
D = {p: regions(p) for p in pr}
nm = ['y']+[f'{c}{b}' for c in ('', 'x3*', 'x5*', 'x15*') for b in ('1', 'q2', 'q3', 'q5')]
for i, lab in enumerate(['I', 'II/p', 'III']):
    rows = {}
    for p in pr:
        x = D[p][i]
        if i == 1: x = x*(1/P.of(p, K, p))
        b = basis(p, ['1', 'q2', 'q3', 'q5']); ch = [1, kr(-3, p), kr(5, p), kr(-15, p)]
        rows[p] = [x.mod(1)]+[c*v % p for c in ch for v in b]
    print(lab, show(fit(rows, pr, nm), nm))
