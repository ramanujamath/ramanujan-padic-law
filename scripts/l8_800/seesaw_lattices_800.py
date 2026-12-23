#!/usr/bin/env python3
"""L8 at 1/800 (rem:L8m800left): the see-saw splitting at the small CM points Q1 = (t, tau_e), Q1' = (-1/(2t), tau_e/(2 tau_e+1))
of X_0(4) x X_0(4), t = 1 + 3s/2, tau_e = s/2, s = sqrt(-2); Q1' = (-1/11 + 3s/22, 1/3 + s/6).
V = M_2(Q), Q = det, L = {[[a,b],[4c,d]] : a,b,c,d in Z}, w(z1,z2) = [[z1,-z1 z2],[1,-z2]] = W0 + s W1 (W0, W1 rational);
U = span(W0, W1) is the rational (definite) plane of the pair, N = L cap U, P = L cap U^perp.
Prints the binary Q-forms of N and P (Q = det), their discriminants, and the index [L : N + P].
Usage: python3 seesaw_lattices_800.py -> data/anomalous/families/motz/l8_800_seesaw.txt"""
import cypari2, os
pari = cypari2.Pari()
pari('B(x,y)=x[1]*y[4]+x[4]*y[1]-x[2]*4*y[3]-4*x[3]*y[2]')   # bilinear form of det in L-coordinates (a,b,c,d), entry (2,1) = 4c
pari('Gm(M)=matrix(#M,#M,i,j,B(M[,i],M[,j]))')
out = []
for name, (a1, b1, a2, b2) in {'Q1': ('1', '3/2', '0', '1/2'), "Q1'": ('-1/11', '3/22', '1/3', '1/6')}.items():
    pari(f'a1={a1};b1={b1};a2={a2};b2={b2};')
    # W0, W1 in L-coordinates (a, b, c = entry21/4, d)
    pari('W0=[a1, -(a1*a2-2*b1*b2), 1/4, -a2]~; W1=[b1, -(a1*b2+a2*b1), 0, -b2]~; A=Mat([W0,W1]);')
    pari('C=matker(A~)~; C=C*denominator(C); Nb=matkerint(C);')                      # Z^4 cap span(W0,W1)
    pari('D=matrix(2,4,k,i,B(matid(4)[,i],[W0,W1][k])); D=D*denominator(D); Pb=matkerint(D);')
    gN = pari('Gm(Nb)'); gP = pari('Gm(Pb)')
    idx = pari('abs(matdet(concat(Nb,Pb)))')
    for lab, g, b in (('N', gN, pari('Nb')), ('P', gP, pari('Pb'))):
        q = [g[0, 0] / 2, g[0, 1], g[1, 1] / 2]
        out.append(f'{name} {lab}: basis (L-coords) {b}; Q = det on it = [{q[0]}, {q[1]}, {q[2]}], disc {q[1]**2 - 4*q[0]*q[2]}')
    out.append(f'{name}: [L : N + P] = {idx}; Q(W0) = {pari("B(W0,W0)/2")}, Q(W1) = {pari("B(W1,W1)/2")}, B(W0,W1) = {pari("B(W0,W1)")}')
p = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../data/anomalous/families/motz/l8_800_seesaw.txt')
open(p, 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
