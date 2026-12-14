"""For each C-family, the dimension of the weight-4 cusp forms of level N (old and new) with the Atkin-Lehner signature
of g (signatures from scripts/g3_al_symmetry.py). This is the cuspidal part of the eps-isotypic piece V_eps in
Allen-Long-Saad's H^1 (Prop. prop:asd). Result (2026-12-14): 0 for 6A, (10,3,9), L5, L8, (17,6,72); 3 for L9 (N = 36).
Exact: kernel of the stacked (W_Q - eps_Q) on PARI's basis of S_4(Gamma_0(N)) (mfinit(..., 1), mfatkininit)."""
import cypari2
P = cypari2.Pari(); P.allocatemem(10**9)
FAMS = {'6A': (6, {2: 1, 3: -1, 6: -1}), '(10,3,9)': (6, {2: -1, 3: 1, 6: -1}), 'L5': (5, {5: -1}), 'L8': (8, {8: -1}),
        '(17,6,72)': (12, {3: -1, 4: 1, 12: -1}), 'L9': (36, {4: 1, 9: 1, 36: 1})}
for nm, (N, eps) in FAMS.items():
    P(f'mf=mfinit([{N},4],1)'); d = int(P('mfdim(mf)')); bl = []
    for i, (Q, e) in enumerate(eps.items()):
        P(f'A=mfatkininit(mf,{Q}); M{i}=A[2]*A[3]-({e})*matid({d})'); bl.append(f'M{i}')
    print(nm, 'N =', N, 'dim S_4 =', d, 'dim of g-signature part =', len(P('matker(matconcat([' + ';'.join(bl) + ']))')))
